"""Necessary fixed-mesh magnetic pairing checks in d=2,3, not a moving-interface solver."""

from pathlib import Path
import itertools
import json
import math

import numpy as np


def simplex_rule(vertices, order=4):
    """Positive product Gauss rule under the Duffy simplex map."""
    dimension = len(vertices) - 1
    ambient = vertices.shape[1]
    if dimension == 1:
        jacobian = np.linalg.norm(vertices[1] - vertices[0])
    elif dimension == 2 and ambient == 3:
        jacobian = np.linalg.norm(np.cross(vertices[1] - vertices[0], vertices[2] - vertices[0]))
    else:
        jacobian = abs(np.linalg.det((vertices[1:] - vertices[0]).T))
    nodes, weights = np.polynomial.legendre.leggauss(order)
    nodes, weights = (nodes + 1) / 2, weights / 2
    for ids in itertools.product(range(order), repeat=dimension):
        remaining = 1.
        bary = []
        weight = jacobian
        for k, index in enumerate(ids):
            bary.append(remaining * nodes[index])
            weight *= weights[index] * (1 - nodes[index]) ** (dimension - 1 - k)
            remaining *= 1 - nodes[index]
        bary.append(remaining)
        yield np.array(bary) @ vertices, weight


def mesh(d, divisions):
    grid = list(itertools.product(range(divisions + 1), repeat=d))
    vertices = np.array(grid, dtype=float) / divisions
    lookup = {p: i for i, p in enumerate(grid)}
    elements = []
    for base in itertools.product(range(divisions), repeat=d):
        for perm in itertools.permutations(range(d)):
            p = list(base)
            cell = [lookup[tuple(p)]]
            for axis in perm:
                p = p.copy()
                p[axis] += 1
                cell.append(lookup[tuple(p)])
            elements.append(tuple(cell))
    edges = {}
    quadratic_nodes = list(vertices)
    cells = []
    faces = {}
    pairs = list(itertools.combinations(range(d + 1), 2))
    for cell_index, element in enumerate(elements):
        ids = list(element)
        for a, b in pairs:
            edge = tuple(sorted((element[a], element[b])))
            if edge not in edges:
                edges[edge] = len(quadratic_nodes)
                quadratic_nodes.append((vertices[edge[0]] + vertices[edge[1]]) / 2)
            ids.append(edges[edge])
        coordinates = vertices[list(element)]
        affine = np.column_stack([np.ones(d + 1), coordinates])
        inverse = np.linalg.inv(affine)
        cells.append({"linear_ids": list(element), "quadratic_ids": ids,
                      "inverse": inverse, "gradients": inverse[1:, :].T,
                      "volume": abs(np.linalg.det(affine)) / math.factorial(d),
                      "coordinates": coordinates})
        for omitted in range(d + 1):
            face = tuple(sorted(element[k] for k in range(d + 1) if k != omitted))
            faces.setdefault(face, []).append(cell_index)
    return vertices, np.array(quadratic_nodes), cells, faces, pairs


def shape_quadratic(bary, gradients, pairs):
    shape = [value * (2 * value - 1) for value in bary]
    derivative = [(4 * bary[k] - 1) * gradients[k] for k in range(len(bary))]
    for a, b in pairs:
        shape.append(4 * bary[a] * bary[b])
        derivative.append(4 * (bary[a] * gradients[b] + bary[b] * gradients[a]))
    return np.array(shape), np.array(derivative)


def divergence_free_velocity(quadratic_nodes, cells, pairs, d):
    rows = []
    for node, p in enumerate(quadratic_nodes):
        for component in range(d):
            if p[component] in (0., 1.):
                row = np.zeros(d * len(quadratic_nodes))
                row[d * node + component] = 1
                rows.append(row)
    for cell in cells:
        for bary in np.eye(d + 1):
            _, gradients = shape_quadratic(bary, cell['gradients'], pairs)
            row = np.zeros(d * len(quadratic_nodes))
            for node, derivative in zip(cell['quadratic_ids'], gradients):
                row[d * node:d * node + d] += derivative
            rows.append(row)
    constraints = np.array(rows)
    _, singular, right = np.linalg.svd(constraints, full_matrices=True)
    rank = np.count_nonzero(singular > 1.e-9)
    assert rank < right.shape[0]
    rng = np.random.default_rng(104 + d)
    vector = right[rank:].T @ rng.normal(size=right.shape[0] - rank)
    vector /= np.max(abs(vector))
    residual = float(np.max(abs(constraints @ vector)))
    assert residual < 3.e-12
    return vector.reshape(-1, d), residual


def run(d, divisions):
    vertices, quadratic_nodes, cells, faces, pairs = mesh(d, divisions)
    velocity, velocity_residual = divergence_free_velocity(quadratic_nodes, cells, pairs, d)
    rng = np.random.default_rng(232 + d)
    continuous_magnetization = rng.normal(size=(len(vertices), d))
    applied = np.zeros(d)
    applied[0] = .7
    stiffness = np.zeros((len(vertices), len(vertices)))
    mean = np.zeros(len(vertices))
    for cell in cells:
        ids = cell['linear_ids']
        stiffness[np.ix_(ids, ids)] += cell['volume'] * cell['gradients'] @ cell['gradients'].T
        mean[ids] += cell['volume'] / (d + 1)
    augmented = np.block([[stiffness, mean[:, None]], [mean[None, :], np.zeros((1, 1))]])

    def potential(local_values):
        rhs = np.zeros(len(vertices))
        for cell, values in zip(cells, local_values):
            rhs[cell['linear_ids']] -= cell['volume'] * (cell['gradients'] @ values.mean(axis=0))
        phi = np.linalg.solve(augmented, np.append(rhs, 0))[:-1]
        field = np.array([applied + phi[cell['linear_ids']] @ cell['gradients'] for cell in cells])
        return phi, field

    m0 = np.array([continuous_magnetization[cell['linear_ids']] for cell in cells])
    _, h0 = potential(m0)
    epsilon = .01
    magnetization = m0 + epsilon * h0[:, None, :]
    phi, field = potential(magnetization)
    residual_central = np.zeros_like(magnetization)
    residual_upwind = np.zeros_like(magnetization)
    transport_against_field = 0.
    rotation_against_field = 0.
    stress_volume_work = 0.
    relaxation = 0.
    centered_self = 0.
    for k, cell in enumerate(cells):
        gradient_m = magnetization[k].T @ cell['gradients']
        velocity_values = velocity[cell['quadratic_ids']]
        h = field[k]
        for point, weight in simplex_rule(cell['coordinates']):
            bary = np.append(1., point) @ cell['inverse']
            quadratic, derivative = shape_quadratic(bary, cell['gradients'], pairs)
            u = quadratic @ velocity_values
            gradient_u = velocity_values.T @ derivative
            m = bary @ magnetization[k]
            advective = gradient_m @ u + .5 * np.trace(gradient_u) * m
            if d == 2:
                curl = gradient_u[1, 0] - gradient_u[0, 1]
                rotational = .5 * curl * np.array([-m[1], m[0]])
            else:
                curl = np.array([gradient_u[2, 1] - gradient_u[1, 2],
                                 gradient_u[0, 2] - gradient_u[2, 0],
                                 gradient_u[1, 0] - gradient_u[0, 1]])
                rotational = .5 * np.cross(curl, m)
            residual_central[k] += weight * np.outer(bary, advective - rotational + m - h)
            transport_against_field += weight * (advective @ h)
            rotation_against_field += weight * (rotational @ h)
            centered_self += weight * (advective @ m)
            magnetic_stress = np.outer(h, h) + .5 * (np.outer(h, m) + np.outer(m, h)) - .5 * (h @ h) * np.eye(d)
            stress_volume_work += weight * np.sum(magnetic_stress * gradient_u)
            relaxation += weight * ((m - h) @ (m - h))

    upwind_entropy = 0.
    upwind_self = 0.
    stress_boundary_work = 0.
    wall_torque = 0.
    for face, neighbors in faces.items():
        face_vertices = vertices[list(face)]
        minus = neighbors[0]
        cell_minus = cells[minus]
        if d == 2:
            edge = face_vertices[1] - face_vertices[0]
            normal = np.array([edge[1], -edge[0]])
        else:
            normal = np.cross(face_vertices[1] - face_vertices[0], face_vertices[2] - face_vertices[0])
        normal /= np.linalg.norm(normal)
        if normal @ (face_vertices.mean(axis=0) - cell_minus['coordinates'].mean(axis=0)) < 0:
            normal = -normal
        for point, weight in simplex_rule(face_vertices, order=6):
            bary_minus = np.append(1., point) @ cell_minus['inverse']
            quadratic, _ = shape_quadratic(bary_minus, cell_minus['gradients'], pairs)
            u = quadratic @ velocity[cell_minus['quadratic_ids']]
            m_minus = bary_minus @ magnetization[minus]
            h_minus = field[minus]
            normal_speed = u @ normal
            if len(neighbors) == 2:
                plus = neighbors[1]
                bary_plus = np.append(1., point) @ cells[plus]['inverse']
                m_plus = bary_plus @ magnetization[plus]
                h_plus = field[plus]
                jump_m = m_minus - m_plus
                central_vector = -.5 * normal_speed * jump_m
                upwind_vector = .5 * abs(normal_speed) * jump_m
                residual_central[minus] += weight * np.outer(bary_minus, central_vector)
                residual_central[plus] += weight * np.outer(bary_plus, central_vector)
                residual_upwind[minus] += weight * np.outer(bary_minus, upwind_vector)
                residual_upwind[plus] -= weight * np.outer(bary_plus, upwind_vector)
                transport_against_field += weight * (central_vector @ (h_minus + h_plus))
                centered_self += weight * (central_vector @ (m_minus + m_plus))
                upwind_entropy += weight * (upwind_vector @ (jump_m - h_minus + h_plus))
                upwind_self += weight * (upwind_vector @ jump_m)
            else:
                stress = np.outer(h_minus, h_minus) + .5 * (np.outer(h_minus, m_minus) + np.outer(m_minus, h_minus)) - .5 * (h_minus @ h_minus) * np.eye(d)
                antisymmetric = .5 * (np.outer(m_minus, h_minus) - np.outer(h_minus, m_minus))
                stress_boundary_work += weight * ((stress @ normal) @ u)
                wall_torque += weight * ((antisymmetric @ normal) @ u)

    def energy_rate(residual):
        rate = 0.
        derivative_values = []
        for k, cell in enumerate(cells):
            mass = cell['volume'] / ((d + 1) * (d + 2)) * (np.ones((d + 1, d + 1)) + np.eye(d + 1))
            derivative = -np.linalg.solve(mass, residual[k])
            derivative_values.append(derivative)
            entropy = magnetization[k] - field[k]
            rate += np.sum(entropy * (mass @ derivative))
        return float(rate), np.array(derivative_values)

    central_rate, central_derivative = energy_rate(residual_central)
    upwind_rate, _ = energy_rate(residual_central + residual_upwind)
    magnetic_work = transport_against_field - rotation_against_field
    stress_weak_work = stress_volume_work - stress_boundary_work
    defect = magnetic_work - stress_weak_work - wall_torque

    def energy(values):
        _, h = potential(values)
        total = 0.
        for k, cell in enumerate(cells):
            mass = cell['volume'] / ((d + 1) * (d + 2)) * (np.ones((d + 1, d + 1)) + np.eye(d + 1))
            total += .5 * np.sum(values[k] * (mass @ values[k])) + .5 * cell['volume'] * (h[k] @ h[k])
        return total

    step = 1.e-6
    finite_difference = (energy(magnetization + step * central_derivative)
                         - energy(magnetization - step * central_derivative)) / (2 * step)
    central_identity = central_rate + relaxation - magnetic_work
    upwind_identity = upwind_rate + relaxation + upwind_entropy - magnetic_work
    assert abs(centered_self) < 2.e-10
    assert abs(central_identity) < 2.e-10
    assert abs(upwind_identity) < 2.e-10
    assert abs(finite_difference - central_rate) < 2.e-7
    assert upwind_entropy < -1.e-8
    assert abs(defect) > 1.e-5
    return {
        'dimension': d,
        'bulk_elements': len(cells),
        'potential_nodes': len(vertices),
        'velocity_P2_nodes': len(quadratic_nodes),
        'velocity_divergence_and_wall_constraint_residual': velocity_residual,
        'central_transport_self_test': centered_self,
        'upwind_self_test_nonnegative': upwind_self,
        'upwind_full_magnetic_energy_contribution': upwind_entropy,
        'magnetic_relaxation_dissipation': relaxation,
        'transport_rotation_magnetic_work': magnetic_work,
        'original_stress_weak_work': stress_weak_work,
        'original_wall_torque_power': wall_torque,
        'direct_stress_pairing_defect_after_wall_power_removed': defect,
        'central_magnetic_energy_identity_residual': central_identity,
        'upwind_magnetic_energy_identity_residual': upwind_identity,
        'central_magnetic_energy_rate_fd_error': abs(finite_difference - central_rate),
        'scope': 'Actual continuous-P2 velocity, discontinuous-P1 magnetization and continuous-P1 magnetic potential on a fixed simplicial mesh, single material, uniform applied field. Instantaneous operator identities; not a moving two-phase PDE solution or theorem.',
    }


def moving_interface_trace_check(segments):
    from check_geometry_and_magnetic_potential import clip_polygon_below, polygon_area
    from check_magnetization_transport import discrete_velocity_trace, integrate

    d, level = 2, .43
    vertices, _, cells, _, _ = mesh(d, 3)
    m1, m2 = np.array([.3, 1.2]), np.array([.1, -.2])
    applied = np.array([.7, 0.])
    matrix = np.zeros((len(vertices), len(vertices)))
    mean = np.zeros(len(vertices))
    rhs = np.zeros(len(vertices))
    for cell in cells:
        ids = cell['linear_ids']
        volume1 = polygon_area(clip_polygon_below(list(cell['coordinates']), level))
        matrix[np.ix_(ids, ids)] += cell['volume'] * cell['gradients'] @ cell['gradients'].T
        mean[ids] += cell['volume'] / 3
        rhs[ids] -= cell['gradients'] @ (volume1 * m1 + (cell['volume'] - volume1) * m2)
    augmented = np.block([[matrix, mean[:, None]], [mean[None, :], np.zeros((1, 1))]])
    phi = np.linalg.solve(augmented, np.append(rhs, 0))[:-1]
    fields = [applied + phi[cell['linear_ids']] @ cell['gradients'] for cell in cells]
    trace_u, crossings, velocity_error = discrete_velocity_trace(level)

    def trace_h(x):
        for cell, field in zip(cells, fields):
            bary = np.array([1., x, level]) @ cell['inverse']
            if np.min(bary) >= -1.e-11:
                return field
        raise ValueError('Trace point outside mesh')

    def integrate_piece(left, right, function):
        partition = sorted(set([left, right] + [x for x in crossings if left < x < right]))
        return sum(integrate([(a, b)], function) for a, b in zip(partition, partition[1:]))

    nodes = np.linspace(0, 1, segments + 1)
    diagonal, velocity_rhs = np.zeros(segments + 1), np.zeros(segments + 1)
    for j, (left, right) in enumerate(zip(nodes, nodes[1:])):
        diagonal[j:j + 2] += (right - left) / 2
        velocity_rhs[j] += integrate_piece(left, right, lambda q: trace_u(q[0]) * (right - q[0]) / (right - left))
        velocity_rhs[j + 1] += integrate_piece(left, right, lambda q: trace_u(q[0]) * (q[0] - left) / (right - left))
    nodal_velocity = velocity_rhs / diagonal
    interface_remainder, volume_remainder = 0., 0.
    for j, (left, right) in enumerate(zip(nodes, nodes[1:])):
        def relative(x):
            v = (nodal_velocity[j] * (right - x) + nodal_velocity[j + 1] * (x - left)) / (right - left)
            return trace_u(x) - v
        interface_remainder += integrate_piece(left, right, lambda q: .5 * relative(q[0]) * ((m1 - m2) @ trace_h(q[0])))
        volume_remainder += integrate_piece(left, right, lambda q: relative(q[0]))
    assert abs(volume_remainder) < 1.e-12
    assert abs(interface_remainder) > 1.e-6
    return {
        'dimension': 2, 'interface_segments': segments,
        'velocity_divergence_and_wall_residual': velocity_error,
        'interface_kinematic_equation_residual': float(np.max(abs(diagonal * nodal_velocity - velocity_rhs))),
        'integrated_relative_normal_speed': volume_remainder,
        'magnetic_interface_remainder': interface_remainder,
        'scope': 'Actual P2 bulk velocity, P1 magnetic potential, phase-constant magnetization and independent P1 interface. Instantaneous trace compatibility check, not a coupled moving-interface PDE solution.',
    }


if __name__ == '__main__':
    results = {
        'fixed_mesh_pairing': [run(2, 3), run(3, 2)],
        'moving_interface_trace': [moving_interface_trace_check(4), moving_interface_trace_check(8)],
    }
    output = Path(__file__).with_name('full-magnetic-pairing-results.json')
    output.write_text(json.dumps(results, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(results, ensure_ascii=False, indent=2))
