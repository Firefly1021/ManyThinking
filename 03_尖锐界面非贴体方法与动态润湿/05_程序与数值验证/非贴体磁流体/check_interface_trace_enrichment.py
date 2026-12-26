"""Frozen-geometry Stokes/interface block tests; not a full ferrofluid solver."""

from pathlib import Path
import itertools
import json
import math

import numpy as np

from check_full_magnetic_pairing import mesh, shape_quadratic, simplex_rule
from check_geometry_and_magnetic_potential import clip_polygon_below, polygon_area


def clip_convex_polygon(subject, clip):
    """Both polygons are counterclockwise in the horizontal plane."""
    result = [np.array(p) for p in subject]
    for a, b in zip(clip, np.roll(clip, -1, axis=0)):
        edge = b - a
        def sign(p):
            return edge[0] * (p[1] - a[1]) - edge[1] * (p[0] - a[0])
        output = []
        if not result:
            break
        for p, q in zip(result, result[1:] + result[:1]):
            sp, sq = sign(p), sign(q)
            if sp >= -1.e-12:
                output.append(p)
            if (sp >= -1.e-12) != (sq >= -1.e-12):
                output.append(p + sp / (sp - sq) * (q - p))
        result = output
    return result


def plane_section(coordinates, level):
    points = []
    for a, b in itertools.combinations(coordinates, 2):
        if (a[-1] - level) * (b[-1] - level) < 0:
            point = a + (level - a[-1]) / (b[-1] - a[-1]) * (b - a)
            if not any(np.linalg.norm(point - old) < 1.e-11 for old in points):
                points.append(point)
    if not points:
        return None
    points = np.array(points)
    if coordinates.shape[1] == 2:
        return [points[np.argmin(points[:, 0])], points[np.argmax(points[:, 0])]]
    center = points[:, :2].mean(axis=0)
    angles = np.arctan2(points[:, 1] - center[1], points[:, 0] - center[0])
    return points[np.argsort(angles)]


def lower_volume(cell, level, d):
    z = cell['coordinates'][:, -1]
    if level <= min(z):
        return 0.
    if level >= max(z):
        return cell['volume']
    if d == 2:
        return polygon_area(clip_polygon_below(list(cell['coordinates']), level))
    ratio = (level - min(z)) / (max(z) - min(z))
    count = int(np.count_nonzero(z > (max(z) + min(z)) / 2))
    fractions = {1: 1 - (1 - ratio) ** 3,
                 2: 3 * ratio ** 2 - 2 * ratio ** 3,
                 3: ratio ** 3}
    return cell['volume'] * fractions[count]


def build_case(d, bulk_divisions, interface_divisions, return_operators=False):
    level, step, gamma = .43, .1, 1.
    vertices, quadratic_nodes, cells, _, pairs = mesh(d, bulk_divisions)
    dofs = d * len(quadratic_nodes)
    mass = np.zeros((dofs, dofs))
    viscosity = np.zeros_like(mass)
    divergence = np.zeros((len(vertices), dofs))
    potential_stiffness = np.zeros((len(vertices), len(vertices)))
    potential_mean = np.zeros(len(vertices))
    potential_rhs = np.zeros(len(vertices))
    m1, m2 = np.array([.3, 1.2, -.4][:d]), np.array([.1, -.2, .7][:d])
    applied = np.zeros(d)
    applied[0] = .7
    for cell in cells:
        ids = cell['linear_ids']
        qids = cell['quadratic_ids']
        global_dofs = np.array([[d * node + a for a in range(d)] for node in qids]).reshape(-1)
        local_mass = np.zeros((len(global_dofs), len(global_dofs)))
        local_viscosity = np.zeros_like(local_mass)
        local_divergence = np.zeros((d + 1, len(global_dofs)))
        for point, weight in simplex_rule(cell['coordinates'], order=4):
            bary = np.append(1., point) @ cell['inverse']
            shape, gradients = shape_quadratic(bary, cell['gradients'], pairs)
            local_mass += weight * np.kron(np.outer(shape, shape), np.eye(d))
            for i, gi in enumerate(gradients):
                for j, gj in enumerate(gradients):
                    local_viscosity[i*d:(i+1)*d, j*d:(j+1)*d] += weight * (
                        (gi @ gj) * np.eye(d) + np.outer(gj, gi))
            local_divergence += weight * np.outer(bary, gradients.reshape(-1))
        mass[np.ix_(global_dofs, global_dofs)] += local_mass
        viscosity[np.ix_(global_dofs, global_dofs)] += local_viscosity
        divergence[np.ix_(ids, global_dofs)] += local_divergence
        potential_stiffness[np.ix_(ids, ids)] += cell['volume'] * cell['gradients'] @ cell['gradients'].T
        potential_mean[ids] += cell['volume'] / (d + 1)
        v1 = lower_volume(cell, level, d)
        potential_rhs[ids] -= cell['gradients'] @ (v1 * m1 + (cell['volume'] - v1) * m2)
    potential_matrix = np.block([[potential_stiffness, potential_mean[:, None]],
                                 [potential_mean[None, :], np.zeros((1, 1))]])
    phi = np.linalg.solve(potential_matrix, np.append(potential_rhs, 0))[:-1]
    fields = [applied + phi[cell['linear_ids']] @ cell['gradients'] for cell in cells]
    magnetic_trace = np.array([(m1 - m2) @ h for h in fields])

    if d == 2:
        interface_nodes = np.column_stack([np.linspace(0, 1, interface_divisions + 1),
                                          np.full(interface_divisions + 1, level)])
        interface_cells = [(j, j + 1) for j in range(interface_divisions)]
    else:
        n = interface_divisions
        interface_nodes = np.array([[i / n, j / n, level]
                                    for j in range(n + 1) for i in range(n + 1)])
        interface_cells = []
        for j in range(n):
            for i in range(n):
                a = j * (n + 1) + i
                interface_cells.extend([(a, a + 1, a + n + 2),
                                        (a, a + n + 2, a + n + 1)])
    number = len(interface_nodes)
    interface_mass = np.zeros((number, number))
    interface_stiffness = np.zeros_like(interface_mass)
    coupling = np.zeros((number, dofs))
    trace_geometry = np.zeros(number)
    trace_fluid = np.zeros(dofs)
    trace_squared = 0.
    sections = [plane_section(cell['coordinates'], level) for cell in cells]
    nodal_trace = []
    for point in interface_nodes:
        values = [q for cell, q in zip(cells, magnetic_trace)
                  if np.min(np.append(1., point) @ cell['inverse']) >= -1.e-11]
        nodal_trace.append(float(np.mean(values)))
    nodal_trace = np.array(nodal_trace)

    for sigma in interface_cells:
        coordinates = interface_nodes[list(sigma)]
        affine = np.column_stack([np.ones(d), coordinates[:, :d-1]])
        inverse = np.linalg.inv(affine)
        gradients = inverse[1:, :].T
        measure = np.linalg.norm(coordinates[1] - coordinates[0]) if d == 2 else np.linalg.norm(
            np.cross(coordinates[1] - coordinates[0], coordinates[2] - coordinates[0])) / 2
        interface_mass[np.ix_(sigma, sigma)] += measure / (d * (d + 1)) * (np.ones((d, d)) + np.eye(d))
        interface_stiffness[np.ix_(sigma, sigma)] += measure * gradients @ gradients.T
        for cell, section, q in zip(cells, sections, magnetic_trace):
            if section is None:
                continue
            pieces = []
            if d == 2:
                left = max(coordinates[:, 0].min(), min(p[0] for p in section))
                right = min(coordinates[:, 0].max(), max(p[0] for p in section))
                if right > left + 1.e-12:
                    pieces = [np.array([[left, level], [right, level]])]
            else:
                poly = clip_convex_polygon(np.array(section)[:, :2], coordinates[:, :2])
                if len(poly) >= 3:
                    for j in range(1, len(poly) - 1):
                        triangle = np.array([np.append(poly[0], level),
                                             np.append(poly[j], level), np.append(poly[j + 1], level)])
                        if np.linalg.norm(np.cross(triangle[1] - triangle[0], triangle[2] - triangle[0])) > 1.e-12:
                            pieces.append(triangle)
            for piece in pieces:
                for point, weight in simplex_rule(piece, order=4):
                    surface_bary = np.append(1., point[:d-1]) @ inverse
                    bary = np.append(1., point) @ cell['inverse']
                    shape, _ = shape_quadratic(bary, cell['gradients'], pairs)
                    normal_dofs = [d * k + d - 1 for k in cell['quadratic_ids']]
                    coupling[np.ix_(sigma, normal_dofs)] += weight * np.outer(surface_bary, shape)
                    trace_geometry[list(sigma)] += weight * q * surface_bary
                    trace_fluid[normal_dofs] += weight * q * shape
                    trace_squared += weight * q * q

    constraint_rows = []
    for node, point in enumerate(quadratic_nodes):
        for component in range(d):
            if point[component] in (0., 1.):
                row = np.zeros(dofs)
                row[d * node + component] = 1
                constraint_rows.append(row)
    wall_constraint_count = len(constraint_rows)
    constraint_rows.extend(divergence)
    # The last row is precisely the zero-mean phase-indicator pressure test,
    # since normal velocity is zero on the fixed outer boundary.
    constraint_rows.append(coupling.sum(axis=0))
    constraints = np.array(constraint_rows)
    _, singular, right = np.linalg.svd(constraints, full_matrices=True)
    rank = np.count_nonzero(singular > 1.e-9)
    solenoidal = right[rank:].T
    assert np.max(abs(constraints @ solenoidal)) < 3.e-11
    reduced_mass = solenoidal.T @ mass @ solenoidal
    reduced_viscosity = solenoidal.T @ viscosity @ solenoidal
    reduced_coupling = coupling @ solenoidal
    reduced_trace_fluid = trace_fluid @ solenoidal
    residual_trace_geometry = trace_geometry - nodal_trace @ interface_mass
    residual_trace_fluid = reduced_trace_fluid - nodal_trace @ reduced_coupling
    residual_squared = (trace_squared - 2 * nodal_trace @ trace_geometry
                        + nodal_trace @ interface_mass @ nodal_trace)
    assert residual_squared > 1.e-12
    normalization = np.sqrt(residual_squared)
    new_geometry_row = residual_trace_geometry / normalization
    new_fluid_row = residual_trace_fluid / normalization

    # A constant trace is already in the old scalar space and must not create
    # a redundant new curvature coefficient.
    constant = 2.7
    constant_nodes = np.full(number, constant)
    constant_geometry = constant * interface_mass.sum(axis=0)
    constant_fluid = constant * reduced_coupling.sum(axis=0)
    constant_squared = constant * constant * interface_mass.sum()
    constant_residual_squared = (constant_squared - 2 * constant_nodes @ constant_geometry
                                 + constant_nodes @ interface_mass @ constant_nodes)
    assert abs(constant_residual_squared) < 1.e-12
    assert np.max(abs(constant_geometry - constant_nodes @ interface_mass)) < 1.e-12
    assert np.max(abs(constant_fluid - constant_nodes @ reduced_coupling)) < 1.e-12
    assert np.max(abs(np.zeros(number) @ interface_mass)) == 0

    old_constraint = np.hstack([-reduced_coupling, interface_mass])
    new_constraint = np.append(-new_fluid_row, new_geometry_row)[None, :]
    old_rank = np.linalg.matrix_rank(old_constraint, tol=1.e-10)
    new_rank = np.linalg.matrix_rank(np.vstack([old_constraint, new_constraint]), tol=1.e-10)
    assert new_rank == old_rank + 1

    rng = np.random.default_rng(673 + d)
    old_velocity = rng.normal(size=solenoidal.shape[1])
    old_velocity /= np.max(abs(solenoidal @ old_velocity))
    fluid_rhs = reduced_mass @ old_velocity / step

    if return_operators:
        return dict(d=d, level=level, step=step, gamma=gamma, vertices=vertices,
                    quadratic_nodes=quadratic_nodes, cells=cells, pairs=pairs,
                    interface_nodes=interface_nodes, interface_cells=interface_cells,
                    interface_mass=interface_mass, interface_stiffness=interface_stiffness,
                    coupling=coupling, trace_geometry=trace_geometry,
                    trace_fluid=trace_fluid, fields=fields, m1=m1, m2=m2,
                    potential_matrix=potential_matrix, solenoidal=solenoidal,
                    reduced_mass=reduced_mass, reduced_viscosity=reduced_viscosity,
                    reduced_coupling=reduced_coupling, old_velocity=old_velocity,
                    fluid_rhs=fluid_rhs, wall_constraint_count=wall_constraint_count,
                    pressure_dofs=int(rank-wall_constraint_count))

    def solve(geometry_matrix, fluid_matrix):
        n_u, n_v, n_k = solenoidal.shape[1], number, len(geometry_matrix)
        matrix = np.block([
            [reduced_mass / step + reduced_viscosity, np.zeros((n_u, n_v)), -gamma * fluid_matrix.T],
            [np.zeros((n_v, n_u)), gamma * step * interface_stiffness, gamma * geometry_matrix.T],
            [-gamma * fluid_matrix, gamma * geometry_matrix, np.zeros((n_k, n_k))],
        ])
        rhs = np.concatenate([fluid_rhs, np.zeros(n_v + n_k)])
        solution = np.linalg.solve(matrix, rhs)
        u, v = solution[:n_u], solution[n_u:n_u+n_v]
        remainder = .5 * (reduced_trace_fluid @ u - trace_geometry @ v)
        block_residual = float(np.max(abs(matrix @ solution - rhs)))
        new_nodes = interface_nodes.copy()
        new_nodes[:, -1] += step * v
        area = 0.
        volume = 0.
        for sigma in interface_cells:
            p = new_nodes[list(sigma)]
            if d == 2:
                area += np.linalg.norm(p[1] - p[0])
                volume += (p[1, 0] - p[0, 0]) * p[:, 1].mean()
            else:
                cross = np.cross(p[1] - p[0], p[2] - p[0])
                area += np.linalg.norm(cross) / 2
                volume += cross[2] / 2 * p[:, 2].mean()
        energy = (.5 * u @ reduced_mass @ u + gamma * area
                  + step * u @ reduced_viscosity @ u
                  - .5 * old_velocity @ reduced_mass @ old_velocity - gamma)
        paired_identity = u @ (reduced_mass / step + reduced_viscosity) @ u + gamma * step * v @ interface_stiffness @ v - fluid_rhs @ u
        assert block_residual < 1.e-10
        assert abs(paired_identity) < 1.e-10
        assert abs(volume - level) < 1.e-11
        assert energy <= 1.e-10
        return {'matrix_unknowns': len(solution), 'block_equation_residual': block_residual,
                'magnetic_interface_remainder': float(remainder),
                'volume_error': float(abs(volume - level)),
                'geometric_energy_inequality_lhs': float(energy),
                'paired_block_identity_error': float(paired_identity),
                'linear_system_condition_number': float(np.linalg.cond(matrix)),
                'velocity': u, 'surface_velocity': v}

    lumped_mass = np.diag(interface_mass.sum(axis=1))
    old_lumped = solve(lumped_mass, reduced_coupling)
    consistent = solve(interface_mass, reduced_coupling)
    enriched = solve(np.vstack([interface_mass, new_geometry_row]),
                     np.vstack([reduced_coupling, new_fluid_row]))
    assert abs(enriched['magnetic_interface_remainder']) < 1.e-11
    assert abs(consistent['magnetic_interface_remainder']) > 1.e-8
    assert enriched['matrix_unknowns'] == consistent['matrix_unknowns'] + 1
    change = float(np.linalg.norm(enriched['velocity'] - consistent['velocity']))
    for result in [old_lumped, consistent, enriched]:
        del result['velocity']
        del result['surface_velocity']
    return {
        'dimension': d, 'bulk_elements': len(cells), 'interface_vertices': number,
        'full_velocity_dofs_after_wall_conditions': dofs - wall_constraint_count,
        'pressure_dofs_including_phase_indicator': int(rank - wall_constraint_count),
        'full_interface_position_dofs_after_wall_conditions': int(d * number - sum(
            int(p[a] in (0., 1.)) for p in interface_nodes for a in range(d - 1))),
        'curvature_dofs_before_after': [number, number + 1],
        'pressure_and_wall_constraints_residual': float(np.max(abs(constraints @ solenoidal))),
        'base_constraint_rank': int(old_rank), 'enriched_constraint_rank': int(new_rank),
        'magnetic_trace_residual_basis_L2_norm': float(normalization),
        'lumped_base': old_lumped,
        'consistent_base': consistent,
        'consistent_enriched': enriched,
        'enrichment_changes_velocity_coefficients': change,
        'zero_or_constant_trace_requires_extra_basis': False,
        'constant_trace_residual_squared': float(constant_residual_squared),
        'amplitude_invariance': 'The enriched function space depends on the direction, not magnitude, of a nonzero residual trace. This is not a guarantee of smooth reduction to the un-enriched algorithm as field amplitude tends to zero.',
        'scope': 'Actual selected P2/P1+phase-indicator fluid spaces, reduced by exact algebraic nullspace solely for verification; frozen flat interface and magnetic data. One linear unsteady-Stokes/interface block. Not a full ferrofluid time step, moving-interface energy theorem, or mesh-uniform conditioning result.',
    }


if __name__ == '__main__':
    results = [build_case(2, 3, 4), build_case(3, 2, 2)]
    path = Path(__file__).with_name('interface-trace-enrichment-results.json')
    path.write_text(json.dumps(results, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(results, ensure_ascii=False, indent=2))
