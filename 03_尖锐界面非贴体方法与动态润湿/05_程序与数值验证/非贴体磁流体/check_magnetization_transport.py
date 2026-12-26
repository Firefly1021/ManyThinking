"""Algebraic transport audits, not a coupled ferrofluid PDE solver."""

from pathlib import Path
import itertools
import json

import numpy as np


GAUSS_NODES, GAUSS_WEIGHTS = np.polynomial.legendre.leggauss(8)


def integrate(bounds, function):
    grids = [((hi - lo) * GAUSS_NODES / 2 + (hi + lo) / 2,
              (hi - lo) * GAUSS_WEIGHTS / 2) for lo, hi in bounds]
    value = 0.
    for indices in itertools.product(range(8), repeat=len(bounds)):
        point = np.array([grids[k][0][j] for k, j in enumerate(indices)])
        weight = np.prod([grids[k][1][j] for k, j in enumerate(indices)])
        value += weight * function(point)
    return float(value)


def quadratic_identity(d):
    rng = np.random.default_rng(140 + d)
    coefficients = rng.normal(size=(2, 2, d, d + 1))
    chi = [2., 1.]
    level = .43

    def magnetization(phase, side, p):
        return coefficients[phase, side] @ np.append(1., p)

    def velocity(p):
        x, z = p[0], p[-1]
        value = np.zeros(d)
        value[0] = x * (1 - x) * (1 - 2 * z)
        value[-1] = -(1 - 2 * x) * z * (1 - z)
        return value

    def interface_point(q):
        return np.append(q, level)

    volume = 0.
    rotation_residual = 0.
    for phase, (bottom, top) in enumerate([(0, level), (level, 1)]):
        for side, (left, right) in enumerate([(0, .5), (.5, 1)]):
            bounds = [(left, right)] + ([(0, 1)] if d == 3 else []) + [(bottom, top)]
            gradient = coefficients[phase, side, :, 1:]
            volume += integrate(bounds, lambda p: (
                (gradient @ velocity(p)) @ magnetization(phase, side, p) / chi[phase]))
            p = np.array([(lo + hi) / 2 for lo, hi in bounds])
            m = magnetization(phase, side, p)
            scalar = 2 * (p[0] * (1 - p[0]) + p[-1] * (1 - p[-1]))
            if d == 2:
                rotation = scalar / 2 * np.array([-m[1], m[0]])
            else:
                rotation = np.cross(np.array([0., -scalar, 0.]), m) / 2
            rotation_residual = max(rotation_residual, abs(m @ rotation))

    centered_face = 0.
    upwind_dissipation = 0.
    for phase, (bottom, top) in enumerate([(0, level), (level, 1)]):
        bounds = ([(0, 1)] if d == 3 else []) + [(bottom, top)]

        def centered(q):
            p = np.insert(q, 0, .5)
            minus, plus = magnetization(phase, 0, p), magnetization(phase, 1, p)
            return -velocity(p)[0] * (minus - plus) @ (minus + plus) / (2 * chi[phase])

        def dissipative(q):
            p = np.insert(q, 0, .5)
            jump = magnetization(phase, 0, p) - magnetization(phase, 1, p)
            return abs(velocity(p)[0]) * (jump @ jump) / (2 * chi[phase])

        centered_face += integrate(bounds, centered)
        upwind_dissipation += integrate(bounds, dissipative)

    geometry_term, shape_rate = 0., 0.
    for side, (left, right) in enumerate([(0, .5), (.5, 1)]):
        bounds = [(left, right)] + ([(0, 1)] if d == 3 else [])

        def squared_jump(q):
            p = interface_point(q)
            m1, m2 = magnetization(0, side, p), magnetization(1, side, p)
            return m1 @ m1 / chi[0] - m2 @ m2 / chi[1]

        geometry_term += integrate(bounds, lambda q: -.5 * (
            velocity(interface_point(q))[-1] - .2 * (2 * q[0] - 1)) * squared_jump(q))
        shape_rate += integrate(bounds, lambda q: .5 * .2 * (2 * q[0] - 1) * squared_jump(q))

    def energy(time):
        result = 0.
        for phase in range(2):
            for side, (left, right) in enumerate([(0, .5), (.5, 1)]):
                bounds = [(left, right)] + ([(0, 1)] if d == 3 else [])

                def vertical_integral(q):
                    cap = level + time * .2 * (2 * q[0] - 1)
                    low, high = (0., cap) if phase == 0 else (cap, 1.)
                    return integrate([(low, high)], lambda z: (
                        magnetization(phase, side, np.append(q, z[0]))
                        @ magnetization(phase, side, np.append(q, z[0]))) / (2 * chi[phase]))

                result += integrate(bounds, vertical_integral)
        return result

    eps = 1.e-6
    finite_difference = (energy(eps) - energy(-eps)) / (2 * eps)
    lhs = volume + centered_face + upwind_dissipation + geometry_term
    residual = lhs - shape_rate - upwind_dissipation
    assert abs(residual) < 2.e-12
    assert abs(shape_rate - finite_difference) < 3.e-8
    assert rotation_residual < 1.e-12
    return {
        "dimension": d,
        "volume_transport": volume,
        "centered_internal_face_term": centered_face,
        "upwind_dissipation": upwind_dissipation,
        "geometric_interface_correction": geometry_term,
        "shape_energy_rate": shape_rate,
        "weighted_quadratic_identity_residual": residual,
        "shape_energy_rate_fd_error": abs(shape_rate - finite_difference),
        "rotation_self_test_error": rotation_residual,
        "scope": "Polynomial fields on moving phase boxes; verifies the transport quadratic identity, not a finite-element solution or full magnetic-energy theorem.",
    }


def discrete_velocity_trace(level):
    """A continuous P2 velocity with exact elementwise zero divergence."""
    size = 3
    vertices = [np.array([i / size, j / size])
                for j in range(size + 1) for i in range(size + 1)]
    triangles = []
    for j in range(size):
        for i in range(size):
            a = j * (size + 1) + i
            triangles.extend([(a, a + 1, a + size + 2),
                              (a, a + size + 2, a + size + 1)])
    nodes = list(vertices)
    edge_nodes = {}
    cells = []
    pairs = [(0, 1), (1, 2), (2, 0)]
    for tri in triangles:
        ids = list(tri)
        for a, b in pairs:
            edge = tuple(sorted((tri[a], tri[b])))
            if edge not in edge_nodes:
                edge_nodes[edge] = len(nodes)
                nodes.append((vertices[edge[0]] + vertices[edge[1]]) / 2)
            ids.append(edge_nodes[edge])
        affine = np.column_stack([np.ones(3), np.array(vertices)[list(tri)]])
        cells.append((ids, np.linalg.inv(affine)))
    nodes = np.array(nodes)
    rows = []
    for k, point in enumerate(nodes):
        for component in range(2):
            if point[component] in (0., 1.):
                row = np.zeros(2 * len(nodes))
                row[2 * k + component] = 1
                rows.append(row)
    for ids, inverse in cells:
        gradients = inverse[1:, :].T
        for bary in np.eye(3):
            basis_gradients = [(4 * bary[k] - 1) * gradients[k] for k in range(3)]
            basis_gradients += [4 * (bary[a] * gradients[b] + bary[b] * gradients[a])
                                for a, b in pairs]
            row = np.zeros(2 * len(nodes))
            for k, gradient in zip(ids, basis_gradients):
                row[2 * k:2 * k + 2] += gradient
            rows.append(row)
    constraints = np.array(rows)
    _, singular, right = np.linalg.svd(constraints, full_matrices=True)
    rank = np.count_nonzero(singular > 1.e-10)
    rng = np.random.default_rng(72)
    coefficients = right[rank:].T @ rng.normal(size=right.shape[0] - rank)
    coefficients /= np.max(abs(coefficients))
    assert np.max(abs(constraints @ coefficients)) < 1.e-12
    coefficients = coefficients.reshape(-1, 2)

    def trace(x):
        for ids, inverse in cells:
            bary = np.array([1., x, level]) @ inverse
            if np.min(bary) >= -1.e-11:
                shape = [b * (2 * b - 1) for b in bary]
                shape += [4 * bary[a] * bary[b] for a, b in pairs]
                return float(np.array(shape) @ coefficients[ids, 1])
        raise ValueError('Point outside the bulk mesh')

    crossings = [0., 1.]
    for a, b in edge_nodes:
        p, q = vertices[a], vertices[b]
        if (p[1] - level) * (q[1] - level) < 0:
            crossings.append(float(p[0] + (level - p[1]) / (q[1] - p[1]) * (q[0] - p[0])))
    return trace, sorted(set(crossings)), float(np.max(abs(constraints @ coefficients.reshape(-1))))


def weak_interface_projection(n):
    c = .43
    trace, crossings, velocity_constraint_error = discrete_velocity_trace(c)

    def exact_interface_integral(left, right, function):
        partition = sorted(set([left, right] + [x for x in crossings if left < x < right]))
        return sum(integrate([(a, b)], function) for a, b in zip(partition, partition[1:]))

    points = np.linspace(0, 1, n + 1)
    diagonal = np.zeros(n + 1)
    rhs = np.zeros(n + 1)
    for j in range(n):
        left, right = points[j:j + 2]
        diagonal[j:j + 2] += (right - left) / 2
        rhs[j] += exact_interface_integral(left, right, lambda q: (
            trace(q[0]) * (right - q[0]) / (right - left)))
        rhs[j + 1] += exact_interface_integral(left, right, lambda q: (
            trace(q[0]) * (q[0] - left) / (right - left)))
    nodal_speed = rhs / diagonal
    moment_zero, moment_x = 0., 0.
    for j in range(n):
        left, right = points[j:j + 2]

        def relative(q):
            x = q[0]
            speed = (nodal_speed[j] * (right - x) + nodal_speed[j + 1] * (x - left)) / (right - left)
            return trace(x) - speed

        moment_zero += exact_interface_integral(left, right, relative)
        moment_x += exact_interface_integral(left, right, lambda q: q[0] * relative(q))
    assert abs(moment_zero) < 1.e-13
    return {
        "interface_segments": n,
        "P2_velocity_divergence_and_wall_constraint_error": velocity_constraint_error,
        "lumped_kinematic_equation_residual": float(np.max(abs(diagonal * nodal_speed - rhs))),
        "integrated_relative_normal_speed": moment_zero,
        "relative_speed_moment_against_x": moment_x,
        "constant_transport_candidate_residual_for_test_x": -.5 * moment_x,
        "scope": "Flat-interface projection of an admissible continuous P2, elementwise divergence-free bulk velocity. Not a coupled PDE solve. Demonstrates that weak kinematics is not pointwise material motion and the candidate does not exactly preserve every constant transport state.",
    }


if __name__ == "__main__":
    # A single face can have negative weighted entropy contribution under an
    # ordinary conservative two-phase upwind flux, although the unweighted
    # upwind contribution is nonnegative.
    a, chi1, chi2, m1, m2 = 1., 2., 1., 2., 1.
    flux = a * m1
    weighted = flux * (m1 / chi1 - m2 / chi2) - .5 * a * (m1 * m1 / chi1 - m2 * m2 / chi2)
    unweighted = flux * (m1 - m2) - .5 * a * (m1 * m1 - m2 * m2)
    assert weighted == -.5 and unweighted == .5
    result = {
        "ordinary_two_phase_upwind_face": {
            "relative_speed": a, "chi1": chi1, "chi2": chi2,
            "m1": m1, "m2": m2,
            "weighted_face_contribution": weighted,
            "unweighted_face_contribution": unweighted,
            "scope": "Single face quadratic-form counterexample; not a full PDE counterexample.",
        },
        "candidate_quadratic_identity": [quadratic_identity(2), quadratic_identity(3)],
        "weak_interface_and_constant_state_audit": [weak_interface_projection(n) for n in (2, 4, 8, 16)],
    }
    path = Path(__file__).with_name("magnetization-transport-results.json")
    path.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))
