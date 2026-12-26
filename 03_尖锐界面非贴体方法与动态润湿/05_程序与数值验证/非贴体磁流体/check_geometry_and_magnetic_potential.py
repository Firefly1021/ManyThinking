"""Check geometric and magnetic-potential identities; not a coupled PDE solver."""

from pathlib import Path
import itertools
import json
import math

import numpy as np


def graph_measure(points, elements):
    d = points.shape[1]
    if d == 2:
        return sum(np.linalg.norm(points[b] - points[a]) for a, b in elements)
    return sum(
        np.linalg.norm(np.cross(points[b] - points[a], points[c] - points[a])) / 2
        for a, b, c in elements
    )


def graph_volume(points, elements):
    if points.shape[1] == 2:
        return sum(
            (points[b, 0] - points[a, 0]) * (points[a, 1] + points[b, 1]) / 2
            for a, b in elements
        )
    return sum(
        np.cross(points[b] - points[a], points[c] - points[a])[2]
        * (points[a, 2] + points[b, 2] + points[c, 2]) / 6
        for a, b, c in elements
    )


def geometry_check(d):
    if d == 2:
        points = np.array([[0, .5], [.25, .5], [.5, .58], [.75, .5], [1, .5]])
        elements = [(i, i + 1) for i in range(4)]
        velocity = np.array([[0, .1], [0, .1], [0, -.3], [0, .1], [0, .1]])
        boundary = [0, 4]
    else:
        n = 4
        points = np.array([[i / n, j / n, .5] for j in range(n + 1) for i in range(n + 1)])
        elements = []
        for j in range(n):
            for i in range(n):
                a = j * (n + 1) + i
                b, c, e = a + 1, a + n + 1, a + n + 2
                elements.extend([(a, b, e), (a, e, c)])
        bump = np.zeros(len(points))
        bump[12] = 1
        points[:, 2] += .08 * bump
        weights = np.zeros(len(points))
        for a, b, c in elements:
            base_area = np.cross(points[b] - points[a], points[c] - points[a])[2] / 2
            weights[[a, b, c]] += base_area / 3
        velocity = np.zeros_like(points)
        velocity[:, 2] = .1 - .1 * weights.sum() / (weights @ bump) * bump
        boundary = [k for k, p in enumerate(points) if p[0] in (0, 1) or p[1] in (0, 1)]

    measure_rate = 0.
    volume_flux = 0.
    for cell in elements:
        if d == 2:
            a, b = cell
            e = points[b] - points[a]
            measure_rate += e @ (velocity[b] - velocity[a]) / np.linalg.norm(e)
            normal_measure = np.array([-e[1], e[0]])
        else:
            a, b, c = cell
            e1, e2 = points[b] - points[a], points[c] - points[a]
            cross = np.cross(e1, e2)
            measure_rate += (
                cross @ (np.cross(velocity[b] - velocity[a], e2)
                         + np.cross(e1, velocity[c] - velocity[a]))
            ) / (2 * np.linalg.norm(cross))
            normal_measure = cross / 2
        volume_flux += normal_measure @ velocity[list(cell)].mean(axis=0)

    eps = 1.e-6
    area_fd = (graph_measure(points + eps * velocity, elements)
               - graph_measure(points - eps * velocity, elements)) / (2 * eps)
    volume_fd = (graph_volume(points + eps * velocity, elements)
                 - graph_volume(points - eps * velocity, elements)) / (2 * eps)
    assert abs(measure_rate - area_fd) < 2.e-9
    assert abs(volume_flux - volume_fd) < 2.e-9
    assert abs(volume_flux) < 1.e-13
    assert np.allclose(velocity[boundary, -1], .1)
    return {
        "dimension": d,
        "surface_measure_rate": float(measure_rate),
        "surface_measure_rate_fd_error": float(abs(measure_rate - area_fd)),
        "volume_flux": float(volume_flux),
        "volume_rate_fd_error": float(abs(volume_flux - volume_fd)),
        "contact_node_vertical_velocity": .1,
        "scope": "Prescribed polyhedral motion; verifies geometric identities, not a PDE solution.",
    }


def clip_polygon_below(poly, height):
    result = []
    for p, q in zip(poly, poly[1:] + poly[:1]):
        inside_p, inside_q = p[1] <= height, q[1] <= height
        if inside_p:
            result.append(p)
        if inside_p != inside_q:
            r = p + (height - p[1]) / (q[1] - p[1]) * (q - p)
            result.append(r)
    return result


def polygon_area(poly):
    if len(poly) < 3:
        return 0.
    return abs(sum(p[0] * q[1] - q[0] * p[1]
                   for p, q in zip(poly, poly[1:] + poly[:1]))) / 2


def magnetic_check(d):
    if d == 2:
        n = 3
        nodes = np.array([[i / n, j / n] for j in range(n + 1) for i in range(n + 1)])
        elements = []
        for j in range(n):
            for i in range(n):
                a = j * (n + 1) + i
                b, c, e = a + 1, a + n + 1, a + n + 2
                elements.extend([(a, b, e), (a, e, c)])
    else:
        nodes = np.array(list(itertools.product([0., 1.], repeat=3)))
        lookup = {tuple(p): i for i, p in enumerate(nodes)}
        elements = []
        for perm in itertools.permutations(range(3)):
            vertices = [np.zeros(3)]
            for axis in perm:
                p = vertices[-1].copy()
                p[axis] = 1
                vertices.append(p)
            elements.append(tuple(lookup[tuple(p)] for p in vertices))

    def assemble(height):
        matrix = np.zeros((len(nodes), len(nodes)))
        rhs = np.zeros(len(nodes))
        mean = np.zeros(len(nodes))
        m1 = np.array([.3, 1.2, -.4][:d])
        m2 = np.array([.1, -.2, .7][:d])
        cut_count = 0
        lower_volume = 0.
        for cell in elements:
            ids = list(cell)
            vertices = nodes[ids]
            affine = np.column_stack([np.ones(d + 1), vertices])
            volume = abs(np.linalg.det(affine)) / math.factorial(d)
            gradients = np.linalg.inv(affine)[1:, :].T
            if d == 2:
                v1 = polygon_area(clip_polygon_below(list(vertices), height))
            else:
                # Uniform barycentric coordinates give a beta law for the sum
                # of the coordinates attached to vertices with z=1.
                count = int(vertices[:, 2].sum())
                fractions = {1: 1 - (1 - height) ** 3,
                             2: 3 * height ** 2 - 2 * height ** 3,
                             3: height ** 3}
                v1 = volume * fractions[count]
            lower_volume += v1
            cut_count += int(1.e-14 < v1 < volume - 1.e-14)
            matrix[np.ix_(ids, ids)] += volume * gradients @ gradients.T
            rhs[ids] -= gradients @ (v1 * m1 + (volume - v1) * m2)
            mean[ids] += volume / (d + 1)
        return matrix, rhs, mean, cut_count, lower_volume

    stiffness, rhs, mean, cut_count, lower_volume = assemble(.43)
    second_stiffness, second_rhs, _, _, _ = assemble(.47)
    augmented = np.block([[stiffness, mean[:, None]],
                          [mean[None, :], np.zeros((1, 1))]])
    phi = np.linalg.solve(augmented, np.append(rhs, 0))[:-1]
    identity = float(phi @ stiffness @ phi - phi @ rhs)
    assert abs(identity) < 1.e-12
    assert abs(mean @ phi) < 1.e-12
    assert np.max(abs(stiffness - second_stiffness)) == 0
    assert np.linalg.norm(rhs - second_rhs) > 0
    assert abs(lower_volume - .43) < 1.e-12
    return {
        "dimension": d,
        "bulk_vertices": len(nodes), "bulk_elements": len(elements),
        "cut_elements": cut_count,
        "lower_phase_volume": lower_volume,
        "potential_energy_identity_error": identity,
        "mean_zero_error": float(abs(mean @ phi)),
        "stiffness_change_after_interface_motion": float(np.max(abs(stiffness - second_stiffness))),
        "rhs_change_after_interface_motion": float(np.linalg.norm(rhs - second_rhs)),
        "scope": "Scalar magnetic-potential Galerkin solve with a prescribed phase jump; not a coupled magnetization-flow energy theorem.",
    }


if __name__ == "__main__":
    result = {"geometry": [geometry_check(2), geometry_check(3)],
              "magnetic_potential": [magnetic_check(2), magnetic_check(3)]}
    path = Path(__file__).with_name("geometry-and-magnetic-potential-results.json")
    path.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))
