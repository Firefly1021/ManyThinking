"""In-place cell geometry on a fixed 2D triangulation with rectangular walls."""
from copy import copy
from time import perf_counter
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from local import LocalALE
from rosensweig.fem.context import AssemblyContext
from rosensweig.fem.mesh import signed_determinants


class CoefficientPatch:
    """Local inputs for FEALPy's Argyris coefficient kernel, using the parent's oriented edges."""

    def __init__(self, geometry, ids):
        mesh = geometry.working.mesh
        self.parent = geometry
        self.ids = ids
        cells = geometry.top.cells[ids]
        edges = geometry.cell_edges[ids].ravel()
        # A vertex on the real wall needs both incident wall normals for its derivative frame.
        # The boundary of the selected patch itself has no such meaning.
        wall_edges = [e for i in np.unique(cells) for e in geometry.wall_edges[i]]
        self.edge_ids = np.union1d(edges, np.asarray(wall_edges, dtype=int))
        endpoints = mesh.edge[self.edge_ids]
        self.vertices = np.unique(endpoints)
        self.cell = np.searchsorted(self.vertices, cells)
        self.edge = np.searchsorted(self.vertices, endpoints)
        self.c2e = np.searchsorted(self.edge_ids, geometry.cell_edges[ids])
        self.wall_vertices = geometry.boundary_node[self.vertices]
        self.wall_faces = geometry.boundary_edge[self.edge_ids]
        self.multi_index_matrix = mesh.multi_index_matrix
        self.space = copy(geometry.working.spaces.potential)
        self.space.mesh = self
        self.space.isCornerNode = self.space.isCornerNode[self.vertices]

    def entity(self, name):
        if name == "cell":
            return self.cell
        if name == "edge":
            return self.edge
        if name == "node":
            return self.parent.working.mesh.node[self.vertices]
        raise KeyError(name)

    def number_of_cells(self):
        return len(self.ids)

    def grad_lambda(self):
        return self.parent.working.mesh.grad_lambda(index=self.ids)

    def cell_to_edge(self):
        return self.c2e

    def boundary_node_flag(self):
        return self.wall_vertices

    def boundary_face_flag(self):
        return self.wall_faces

    def edge_normal(self):
        return self.parent.normals[self.edge_ids]

    def edge_unit_normal(self):
        return self.parent.unit_normals[self.edge_ids]


class HistoricalAreas:
    """Only the requested old triangles are visited. Coordinates belong to the retained state."""

    def __init__(self, nodes, cells):
        self.nodes, self.cells = nodes, cells

    def __getitem__(self, ids):
        return 0.5 * np.abs(signed_determinants(self.nodes, self.cells[ids]))


def transform_gradients(values, inverse):
    packed = values.reshape(len(inverse), -1, 2)
    return (packed @ inverse).reshape(values.shape)


def transform_basis(matrix, values):
    packed = np.moveaxis(values, 2, 1)
    result = matrix @ packed.reshape(len(matrix), matrix.shape[2], -1)
    return np.moveaxis(result.reshape(packed.shape), 1, 2)


class IncrementalALE(LocalALE):
    def __init__(self, top, ctx, cfg):
        super().__init__(top, ctx, cfg)
        self.cfg = cfg
        self.working = AssemblyContext(top, self.ref, cfg["quadrature_order"], cfg["physics"])
        work = self.working
        # FEALPy sometimes returns a broadcast, read-only array. Make it writable once.
        for field in work.fields.values():
            field.gradient = np.array(field.gradient, copy=True, order="C")
        work.potential.basis = np.array(work.potential.basis, copy=True, order="C")
        work.mesh_gradient = np.array(work.mesh_gradient, copy=True, order="C")
        self.cell_edges = np.asarray(work.mesh.cell_to_edge())
        self.boundary_edge = np.asarray(work.mesh.boundary_edge_flag())
        self.boundary_node = np.asarray(work.mesh.boundary_node_flag())
        self.incident_edges = [[] for _ in self.ref]
        self.wall_edges = [[] for _ in self.ref]
        for e, vertices in enumerate(work.mesh.edge):
            for i in vertices:
                self.incident_edges[i].append(e)
                if self.boundary_edge[e]:
                    self.wall_edges[i].append(e)
        self.normals = work.mesh.edge_normal()
        self.unit_normals = work.mesh.edge_unit_normal()
        self.interface_id = {int(i): j for j, i in enumerate(top.interface_nodes)}
        self.coeff_patch = None
        self.updated_edges = np.empty(0, dtype=int)
        self.coord_slots = [self.ref.copy() for _ in range(4)]
        self.speed_slots = [np.zeros_like(self.ref) for _ in range(4)]
        self.coord_support = [[] for _ in range(4)]
        self.speed_support = [[] for _ in range(4)]
        self.slot = -1

    def node_buffer(self, old):
        # At the end of step n+1 the predictor writes n+2 while n+1, n and n-1 may be live.
        self.slot = (self.slot + 1) % len(self.coord_slots)
        dest = self.coord_slots[self.slot]
        stale = self.coord_support[self.slot]
        dest[stale] = self.ref[stale]
        return dest

    def node_velocity(self, new, old, moved):
        speed = self.speed_slots[self.slot]
        speed[self.speed_support[self.slot]] = 0
        speed[moved] = (new[moved] - old[moved]) / self.dt
        self.speed_support[self.slot] = moved
        self.coord_support[self.slot] = list(self.old_support)
        return speed

    def geometry(self, top, nodes, order, physics):
        c, ref, ids = self.working, self.template, self.moved
        vertices = self.moved_vertices
        self.updated_edges = np.asarray(sorted({e for i in vertices for e in self.incident_edges[i]}), dtype=int)
        if not len(ids):
            return c
        c.mesh.node[vertices] = nodes[vertices]
        interface = [i for i in vertices if i in self.interface_id]
        c.spaces.interface.mesh.node[[self.interface_id[i] for i in interface]] = nodes[interface]
        edges = self.updated_edges
        self.normals[edges] = c.mesh.edge_normal(index=edges)
        self.unit_normals[edges] = self.normals[edges] / np.linalg.norm(self.normals[edges], axis=1)[:, None]
        if self.coeff_patch is None or not np.array_equal(self.coeff_patch.ids, ids):
            self.coeff_patch = CoefficientPatch(self, ids)
        coeff = self.coeff_patch.space.coefficient_matrix()
        c.spaces.potential.coeff[ids] = coeff
        mixing = coeff @ self.inv_coeff[ids]
        cells = top.cells[ids]
        back = self.ref_edges[ids] @ np.linalg.inv(self.edge_matrices(nodes, cells))
        ratio = 1 / np.linalg.det(back)
        c.area[ids] = ref.area[ids] * ratio
        c.weights[ids] = ref.weights[ids] * ratio[:, None]
        c.points[ids] = c.barycentric @ nodes[cells]
        c.mesh_gradient[ids] = transform_gradients(ref.mesh_gradient[ids], back)
        for name, field in c.fields.items():
            g = transform_gradients(ref.field(name).gradient[ids], back)
            if name == "phi":
                c.potential.basis[ids] = transform_basis(mixing, ref.potential.basis[ids])
                g = transform_basis(mixing, g)
            field.gradient[ids] = g
        h = transform_gradients(ref.potential_hessian[ids], back)
        h = transform_gradients(h.swapaxes(-1, -2), back).swapaxes(-1, -2)
        c.potential_hessian[ids] = transform_basis(mixing, h)
        gu = c.velocity.gradient[ids]
        c.velocity_curl[ids] = gu[..., 1, 0] - gu[..., 0, 1]
        c.velocity_divergence[ids] = gu[..., 0, 0] + gu[..., 1, 1]
        c.velocity_strain[ids] = 0.5 * (gu + gu.swapaxes(-1, -2))
        return c

    def history(self, ctx, olds, states, formula):
        old = [SimpleNamespace(area=HistoricalAreas(s.nodes, self.top.cells)) for s in states]
        return super().history(ctx, old, states, formula)

    def validation_contexts(self, olds, states):
        return [AssemblyContext(self.top, s.nodes, self.cfg["quadrature_order"], self.cfg["physics"])
                for s in states]

    def check_geometry(self, c, full):
        persistent = (id(c.mesh), id(c.spaces), id(c.area), id(c.weights), id(c.points),
                      id(c.mesh_gradient), id(c.potential.basis), id(c.potential_hessian),
                      id(c.spaces.potential.coeff), id(self.normals), id(self.unit_normals),
                      *(id(f.gradient) for f in c.fields.values()))
        if hasattr(self, "checked_buffers"):
            assert persistent == self.checked_buffers, "A persistent geometry buffer was replaced"
        self.checked_buffers = persistent
        for name in ("area", "weights", "points", "mesh_gradient", "velocity_curl",
                     "velocity_divergence", "velocity_strain"):
            np.testing.assert_allclose(getattr(c, name), getattr(full, name), atol=1e-10)
        np.testing.assert_array_equal(c.mesh.node, full.mesh.node)
        np.testing.assert_array_equal(c.spaces.interface.mesh.node, full.spaces.interface.mesh.node)
        np.testing.assert_allclose(self.normals, full.mesh.edge_normal(), atol=1e-13)
        np.testing.assert_allclose(self.unit_normals, full.mesh.edge_unit_normal(), atol=1e-13)
        np.testing.assert_allclose(c.spaces.potential.coeff, full.spaces.potential.coeff, atol=1e-11)
        moving = np.zeros(len(self.ref), dtype=bool)
        moving[self.moved_vertices] = True
        np.testing.assert_array_equal(self.updated_edges, np.flatnonzero(moving[full.mesh.edge].any(axis=1)))
        np.testing.assert_array_equal(self.moved, np.flatnonzero(moving[self.top.cells].any(axis=1)))
        # Validation-only snapshots verify untouched rows exactly, independently of the allclose tests.
        cell_arrays = (c.area, c.weights, c.points, c.mesh_gradient, c.potential.basis,
                       c.potential_hessian, c.spaces.potential.coeff, c.velocity_curl,
                       c.velocity_divergence, c.velocity_strain, *(f.gradient for f in c.fields.values()))
        if hasattr(self, "last_verified_cells"):
            fixed = ~moving[self.top.cells].any(axis=1)
            for saved, current in zip(self.last_verified_cells, cell_arrays):
                np.testing.assert_array_equal(saved[fixed], current[fixed])
            fixed_edges = ~moving[full.mesh.edge].any(axis=1)
            np.testing.assert_array_equal(self.last_verified_normals[fixed_edges], self.normals[fixed_edges])
        self.last_verified_cells = [v.copy() for v in cell_arrays]
        self.last_verified_normals = self.normals.copy()

    def install(self, stack, step, validate=False):
        super().install(stack, step, validate=validate)
        original = step.advance_one_step
        def advance_step(top, states, contexts, formula, cfg):
            # Freeze the new physical history on its own geometry before overwriting moving rows.
            start = perf_counter()
            state = states[0]
            c = self.working
            self.samples[state.time] = (c.velocity.value(state.u), c.spin.value(state.w),
                                        c.magnetization.value(state.m), c.potential.grad(state.phi))
            capture = perf_counter() - start
            result = original(top, states, contexts, formula, cfg)
            self.stats.update(history_capture=capture, updated_cells=len(self.moved),
                              updated_edges=len(self.updated_edges),
                              updated_interior_edges=int((~self.boundary_edge[self.updated_edges]).sum()))
            return result
        stack.enter_context(patch.object(step, "advance_one_step", advance_step))
