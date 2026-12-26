"""Local cut-surface mesh cleanup and controlled transport comparison.

Short-edge collapses use a link check; flips improve the minimum local
triangle quality. Each stage is checked for closure, orientation, duplicate
faces, connectedness and unchanged Euler characteristic. This is a tested
prototype, not a general remeshing theorem or optimized mesh generator.
"""
from pathlib import Path
import json
import time
import numpy as np
from prototype import Geometry, cut_mesh, assemble, reconstruction_weights, evaluate
from accuracy_cost import rotation_matrix, geometry_diagnostics, integrate


def quality(tri):
    sides2 = np.sum((tri - np.roll(tri, -1, axis=-2)) ** 2, axis=-1)
    area2 = np.linalg.norm(np.cross(tri[..., 1, :] - tri[..., 0, :], tri[..., 2, :] - tri[..., 0, :]), axis=-1)
    return 2 * np.sqrt(3) * area2 / np.sum(sides2, axis=-1)


def connectivity(vertices, faces):
    pairs = np.array([[0, 1], [1, 2], [2, 0]])
    oriented = faces[:, pairs]
    edges, inverse = np.unique(np.sort(oriented, axis=-1).reshape(-1, 2), axis=0, return_inverse=True)
    fedges = inverse.reshape(-1, 3)
    signs = np.where(oriented[..., 0] < oriented[..., 1], 1, -1)
    edge_faces = [[] for _ in edges]
    neighbors = [set() for _ in vertices]
    vertex_faces = [set() for _ in vertices]
    for f, face in enumerate(faces):
        for v in face:
            vertex_faces[v].add(f)
        for e in fedges[f]:
            edge_faces[e].append(f)
    for a, b in edges:
        neighbors[a].add(b); neighbors[b].add(a)
    return edges, fedges, signs, edge_faces, neighbors, vertex_faces


def check_mesh(geo, vertices, faces, expected_euler):
    edges, fedges, signs, edge_faces, neighbors, _ = connectivity(vertices, faces)
    assert all(len(fs) == 2 for fs in edge_faces)
    assert np.max(np.abs(np.bincount(fedges.ravel(), weights=signs.ravel(), minlength=len(edges)))) == 0
    assert len(np.unique(np.sort(faces, axis=1), axis=0)) == len(faces)
    assert len(vertices) - len(edges) + len(faces) == expected_euler
    reached, stack = {0}, [0]
    while stack:
        for v in neighbors[stack.pop()]:
            if v not in reached:
                reached.add(v); stack.append(v)
    assert len(reached) == len(vertices)
    tri = vertices[faces]
    normals = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    assert np.min(np.sum(normals * geo.normal(tri.mean(axis=1)), axis=1)) > 0


def cleanup(geo, vertices, faces, collapse_fraction=.45, maximum_passes=20):
    vertices, faces = geo.closest(vertices), faces.copy()
    edges, *_ = connectivity(vertices, faces)
    target = collapse_fraction * np.median(np.linalg.norm(vertices[edges[:, 1]] - vertices[edges[:, 0]], axis=1))
    euler = len(vertices) - len(edges) + len(faces)
    collapsed, flipped = 0, 0
    for _ in range(maximum_passes):
        edges, _, _, edge_faces, neighbors, vertex_faces = connectivity(vertices, faces)
        lengths = np.linalg.norm(vertices[edges[:, 1]] - vertices[edges[:, 0]], axis=1)
        candidates = np.argsort(lengths)
        locked = set(); removed_faces = set(); changed = 0
        for edge_id in candidates:
            if lengths[edge_id] >= target:
                break
            a, b = map(int, edges[edge_id])
            neighborhood = neighbors[a] | neighbors[b] | {a, b}
            if neighborhood & locked:
                continue
            opposite = set(faces[edge_faces[edge_id]].ravel()) - {a, b}
            if neighbors[a] & neighbors[b] != opposite:
                continue
            affected = sorted(vertex_faces[a] | vertex_faces[b])
            kept = [f for f in affected if f not in edge_faces[edge_id]]
            new_faces = faces[kept].copy()
            new_faces[new_faces == b] = a
            point = geo.closest(((vertices[a] + vertices[b]) / 2)[None, :])[0]
            new_tri = vertices[new_faces].copy()
            new_tri[new_faces == a] = point
            new_normals = np.cross(new_tri[:, 1] - new_tri[:, 0], new_tri[:, 2] - new_tri[:, 0])
            if np.min(np.sum(new_normals * geo.normal(new_tri.mean(axis=1)), axis=1)) <= 1e-14:
                continue
            # Collapsing a cluster may temporarily decrease a neighboring
            # quality before the next short edge is removed. A strict
            # nondecrease test traps degree-three tiny-cell clusters.
            if np.min(quality(new_tri)) < 1e-5:
                continue
            vertices[a] = point
            faces[kept] = new_faces
            removed_faces.update(edge_faces[edge_id])
            locked.update(neighborhood)
            changed += 1
        if not changed:
            break
        faces = faces[[f not in removed_faces for f in range(len(faces))]]
        used, inverse = np.unique(faces, return_inverse=True)
        vertices = vertices[used]
        faces = inverse.reshape(-1, 3)
        collapsed += changed
        check_mesh(geo, vertices, faces, euler)
    # Improve diagonals while preserving the already constructed surface topology.
    for _ in range(maximum_passes):
        edges, fedges, signs, edge_faces, _, _ = connectivity(vertices, faces)
        existing_edges = {tuple(e) for e in edges}
        locked = set(); changed = 0
        for edge_id, (a, b) in enumerate(edges):
            f0, f1 = edge_faces[edge_id]
            if signs[f0, np.flatnonzero(fedges[f0] == edge_id)[0]] < 0:
                f0, f1 = f1, f0
            c = int(next(iter(set(faces[f0]) - {a, b})))
            d = int(next(iter(set(faces[f1]) - {a, b})))
            if {int(a), int(b), c, d} & locked or tuple(sorted((c, d))) in existing_edges:
                continue
            proposed = np.array([[c, d, b], [d, c, a]])
            old_quality = np.min(quality(vertices[faces[[f0, f1]]]))
            new_quality = np.min(quality(vertices[proposed]))
            if new_quality <= old_quality + 1e-5:
                continue
            tri = vertices[proposed]
            normals = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
            if np.min(np.sum(normals * geo.normal(tri.mean(axis=1)), axis=1)) <= 1e-14:
                continue
            faces[[f0, f1]] = proposed
            locked.update([int(a), int(b), c, d]); changed += 1
        if not changed:
            break
        flipped += changed
        check_mesh(geo, vertices, faces, euler)
    return vertices, faces, dict(collapsed_edges=collapsed, flipped_edges=flipped,
                                 short_edge_threshold=target, final_vertices=len(vertices), final_faces=len(faces),
                                 topology_euler=euler)


def run_case(resolution):
    geo = Geometry('torus')
    vertices, faces, grid = cut_mesh(geo, resolution)
    before = dict(vertices=len(vertices), minimum_triangle_quality=float(np.min(quality(vertices[faces]))))
    start = time.perf_counter()
    vertices, faces, cleaning = cleanup(geo, vertices, faces)
    cleaning['cleanup_seconds'] = time.perf_counter() - start
    start = time.perf_counter(); data = assemble(geo, vertices, faces)
    cleaning['assembly_seconds'] = time.perf_counter() - start
    transport, closure = rotation_matrix(geo, vertices, faces, data)
    cleaning.update(geometry_diagnostics(geo, vertices, faces, data))
    assert closure < 1e-12
    case = (geo, vertices, faces, data, transport, cleaning)
    smooth = integrate(case, 'smooth', 0., .01)
    samples = []
    if resolution == 10:
        for name in ['gaussian', 'patch']:
            for epsilon in [0., 1e-6]:
                for dt in [.02, .1]:
                    samples.append(integrate(case, name, epsilon, dt))
    points = grid[np.abs(geo.level(grid)) < .045]
    if len(points) > 100:
        points = points[np.linspace(0, len(points) - 1, 100).astype(int)]
    selected, weights = reconstruction_weights(geo, vertices, faces, points)
    p = geo.closest(points); normal = geo.normal(p)
    values = []
    rng = np.random.default_rng(20261027); c = rng.normal(size=len(vertices))
    for s in [-.025, .025]:
        loc, lam = reconstruction_weights(geo, vertices, faces, p + s * normal)
        values.append(evaluate(c, faces, loc, lam))
    can_defect = float(np.max(np.abs(values[0] - values[1])))
    assert can_defect < 2e-9
    result = dict(resolution=resolution, before=before, after=cleaning,
                  smooth=smooth, boundedness=samples, can_fiber_max_abs=can_defect)
    print(json.dumps(dict(resolution=resolution, before=before, after=cleaning,
                         smooth_error=smooth['final_l2_error_exact_rigid_rotation'],
                         smooth_min=smooth['all_steps_nodal_min'], smooth_max=smooth['all_steps_nodal_max'])), flush=True)
    return result


if __name__ == '__main__':
    results = []
    path = Path(__file__).with_name('mesh-quality-verification.json')
    for resolution in [10, 14, 18]:
        results.append(run_case(resolution))
        path.write_text(json.dumps(dict(scope='Local cleanup of the same Cartesian-cut torus mesh; full Whitney/Hodge reconstruction after cleanup; finite tested cases, no mesh-uniform guarantee.', cases=results), indent=2), encoding='utf-8')
    print('MESH_QUALITY_AUDIT_COMPLETED', flush=True)
