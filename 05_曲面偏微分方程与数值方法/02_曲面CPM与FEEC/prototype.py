"""Cut-surface Whitney complex, exact smooth-surface lift, and scalar heat.

NumPy only. Independent DOFs live on a triangulated zero level set cut from
a Cartesian tetrahedral background mesh, not at original Cartesian nodes.
All geometry for assembly is lifted by the exact closest point map.
"""
from pathlib import Path
from itertools import permutations
import json
import time
import numpy as np


class Geometry:
    def __init__(self, kind):
        self.kind = kind
        self.axes = np.array([1.1, .85, .65])
        self.major, self.minor = .85, .30

    def level(self, x):
        if self.kind == 'ellipsoid':
            return np.sum((x / self.axes) ** 2, axis=-1) - 1
        rho = np.linalg.norm(x[..., :2], axis=-1)
        return (rho - self.major) ** 2 + x[..., 2] ** 2 - self.minor ** 2

    def normal(self, p):
        if self.kind == 'ellipsoid':
            g = p / self.axes ** 2
        else:
            rho = np.linalg.norm(p[..., :2], axis=-1)
            center = np.zeros_like(p)
            center[..., :2] = self.major * p[..., :2] / rho[..., None]
            g = p - center
        return g / np.linalg.norm(g, axis=-1)[..., None]

    def closest(self, x, derivative=False):
        shape = x.shape
        x = np.asarray(x).reshape(-1, 3)
        eye = np.eye(3)[None, :, :]
        if self.kind == 'ellipsoid':
            a2 = self.axes ** 2
            # Safeguarded root near zero; intended for tubular-neighborhood points.
            low = np.full(len(x), -.45 * np.min(a2))
            high = np.full(len(x), .8)
            def residual(lam):
                return np.sum(a2 * x ** 2 / (a2 + lam[:, None]) ** 2, axis=1) - 1
            if np.any(residual(low) <= 0) or np.any(residual(high) >= 0):
                raise ValueError('Closest-point query outside tested tubular bracket')
            for _ in range(54):
                middle = (low + high) / 2
                positive = residual(middle) > 0
                low = np.where(positive, middle, low)
                high = np.where(positive, high, middle)
            lam = (low + high) / 2
            denominator = a2 + lam[:, None]
            p = a2 * x / denominator
            if derivative:
                w = p / denominator
                scalar = np.sum(p ** 2 / (a2 * denominator), axis=1)
                jac = eye * (a2 / denominator)[:, :, None]
                jac = jac - w[:, :, None] * w[:, None, :] / scalar[:, None, None]
        else:
            rho = np.linalg.norm(x[:, :2], axis=1)
            er = np.zeros_like(x)
            er[:, :2] = x[:, :2] / rho[:, None]
            center = self.major * er
            v = x - center
            length = np.linalg.norm(v, axis=1)
            nv = v / length[:, None]
            p = center + self.minor * nv
            if derivative:
                xy = np.diag([1., 1., 0.])[None, :, :]
                dc = self.major / rho[:, None, None] * (xy - er[:, :, None] * er[:, None, :])
                dv = eye - dc
                jac = dc + self.minor / length[:, None, None] * np.matmul(eye - nv[:, :, None] * nv[:, None, :], dv)
        if derivative:
            return p.reshape(shape), jac.reshape(shape[:-1] + (3, 3))
        return p.reshape(shape)

    def mean_curvature(self, p):
        n = self.normal(p)
        if self.kind == 'ellipsoid':
            a = 1 / self.axes ** 2
            return (np.sum(a) - np.sum(n ** 2 * a, axis=-1)) / np.linalg.norm(p * a, axis=-1)
        rho = np.linalg.norm(p[..., :2], axis=-1)
        er = p[..., :2] / rho[..., None]
        cosine = np.sum(n[..., :2] * er, axis=-1)
        return 1 / self.minor + cosine / rho

    def function_and_laplacian(self, p):
        n = self.normal(p)
        h = self.mean_curvature(p)
        f = p[..., 2] + .2 * p[..., 0] * p[..., 1]
        lap = -h * (n[..., 2] + .2 * (p[..., 0] * n[..., 1] + p[..., 1] * n[..., 0]))
        lap -= .4 * n[..., 0] * n[..., 1]
        return f, lap


def cut_mesh(geo, resolution):
    bounds = ([[-1.35, 1.39], [-1.10, 1.13], [-.90, .94]] if geo.kind == 'ellipsoid'
              else [[-1.25, 1.29], [-1.25, 1.27], [-.48, .50]])
    axes = [np.linspace(a, b, resolution + 1) for a, b in bounds]
    grid = np.stack(np.meshgrid(*axes, indexing='ij'), axis=-1)
    flat = grid.reshape(-1, 3)
    values = geo.level(flat)
    ids = np.arange(len(flat)).reshape(grid.shape[:-1])
    surface_points, triangles, cache = [], [], {}
    def intersection(i, j):
        key = tuple(sorted((int(i), int(j))))
        if key not in cache:
            t = values[i] / (values[i] - values[j])
            cache[key] = len(surface_points)
            surface_points.append(flat[i] + t * (flat[j] - flat[i]))
        return cache[key]
    offsets = []
    for perm in permutations(range(3)):
        v = np.zeros(3, dtype=int)
        chain = [v.copy()]
        for direction in perm:
            v = v.copy(); v[direction] += 1; chain.append(v)
        offsets.append(np.array(chain))
    for i in range(resolution):
        for j in range(resolution):
            for k in range(resolution):
                corner = np.array([i, j, k])
                cube = values[ids[i:i + 2, j:j + 2, k:k + 2]]
                if np.min(cube) >= 0 or np.max(cube) <= 0:
                    continue
                for offset in offsets:
                    q = corner + offset
                    tet = ids[q[:, 0], q[:, 1], q[:, 2]]
                    neg, pos = tet[values[tet] < 0], tet[values[tet] > 0]
                    if len(neg) == 0 or len(pos) == 0:
                        continue
                    if len(neg) == 1 or len(pos) == 1:
                        one, others = (neg, pos) if len(neg) == 1 else (pos, neg)
                        triangles.append([intersection(one[0], v) for v in others])
                    else:
                        qids = [intersection(neg[0], pos[0]), intersection(neg[0], pos[1]),
                                intersection(neg[1], pos[1]), intersection(neg[1], pos[0])]
                        triangles += [[qids[0], qids[1], qids[2]], [qids[0], qids[2], qids[3]]]
    vertices = np.asarray(surface_points)
    faces = np.asarray(triangles, dtype=int)
    tri = vertices[faces]
    normals = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    p = geo.closest(tri.mean(axis=1))
    flip = np.sum(normals * geo.normal(p), axis=1) < 0
    faces[flip] = faces[flip][:, [0, 2, 1]]
    return vertices, faces, flat


class COO:
    def __init__(self, n, rows, cols, vals):
        self.n = n
        keys = np.asarray(rows).ravel() * n + np.asarray(cols).ravel()
        unique, inverse = np.unique(keys, return_inverse=True)
        self.rows, self.cols = unique // n, unique % n
        self.vals = np.bincount(inverse, weights=np.asarray(vals).ravel())
        self.diagonal = np.bincount(self.rows[self.rows == self.cols], weights=self.vals[self.rows == self.cols], minlength=n)

    def dot(self, x):
        return np.bincount(self.rows, weights=self.vals * x[self.cols], minlength=self.n)


def cg(matvec, diagonal, rhs, x0=None, tol=2e-12, maximum=5000):
    x = np.zeros_like(rhs) if x0 is None else x0.copy()
    residual = rhs - matvec(x)
    target = tol * max(np.linalg.norm(rhs), 1e-14)
    if np.linalg.norm(residual) <= target:
        return x, 0
    z = residual / diagonal
    direction = z.copy()
    product = residual @ z
    for iteration in range(1, maximum + 1):
        action = matvec(direction)
        alpha = product / (direction @ action)
        x += alpha * direction
        residual -= alpha * action
        if np.linalg.norm(residual) <= target:
            actual = np.linalg.norm(rhs - matvec(x))
            if actual <= 10 * target:
                return x, iteration
            residual = rhs - matvec(x)
        z = residual / diagonal
        new_product = residual @ z
        direction = z + new_product / product * direction
        product = new_product
    raise RuntimeError(f'PCG failed after {maximum} iterations, residual={np.linalg.norm(residual)}')


def quadrature():
    bary = [[1 / 3] * 3]
    weights = [.225]
    for a, b, w in [(.059715871789770, .470142064105115, .132394152788506),
                    (.797426985353087, .101286507323456, .125939180544827)]:
        bary += [[a, b, b], [b, a, b], [b, b, a]]
        weights += [w] * 3
    return np.array(bary), .5 * np.array(weights)


def assemble(geo, vertices, faces):
    bary, weights = quadrature()
    tri = vertices[faces]
    x = np.einsum('qa,fad->fqd', bary, tri)
    p, dcp = geo.closest(x, derivative=True)
    affine = np.stack([tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]], axis=-1)
    jac = np.matmul(dcp, affine[:, None, :, :])
    metric = np.einsum('fqdi,fqdj->fqij', jac, jac)
    det = metric[..., 0, 0] * metric[..., 1, 1] - metric[..., 0, 1] ** 2
    if np.min(det) <= 0:
        raise ValueError('Degenerate lifted element')
    inverse = np.empty_like(metric)
    inverse[..., 0, 0] = metric[..., 1, 1]
    inverse[..., 1, 1] = metric[..., 0, 0]
    inverse[..., 0, 1] = inverse[..., 1, 0] = -metric[..., 0, 1]
    inverse /= det[..., None, None]
    area = np.sqrt(det) * weights[None, :]
    gradients = np.array([[-1., -1.], [1., 0.], [0., 1.]])
    local_mass = np.einsum('fq,qi,qj->fij', area, bary, bary)
    local_stiff = np.einsum('fq,ai,fqij,bj->fab', area, gradients, inverse, gradients)
    n = len(vertices)
    row = np.broadcast_to(faces[:, :, None], (len(faces), 3, 3))
    col = np.broadcast_to(faces[:, None, :], (len(faces), 3, 3))
    mass, stiff = COO(n, row, col, local_mass), COO(n, row, col, local_stiff)
    local_pairs = np.array([[0, 1], [1, 2], [2, 0]])
    oriented = faces[:, local_pairs]
    canonical = np.sort(oriented, axis=-1)
    edges, inverse_edges = np.unique(canonical.reshape(-1, 2), axis=0, return_inverse=True)
    face_edges = inverse_edges.reshape(-1, 3)
    signs = np.where(oriented[..., 0] < oriented[..., 1], 1., -1.)
    whitney = np.stack([bary[:, a, None] * gradients[b] - bary[:, b, None] * gradients[a]
                        for a, b in local_pairs], axis=1)
    local_h1 = np.einsum('fq,qai,fqij,qbj->fab', area, whitney, inverse, whitney)
    local_h1 *= signs[:, :, None] * signs[:, None, :]
    erow = np.broadcast_to(face_edges[:, :, None], (len(faces), 3, 3))
    ecol = np.broadcast_to(face_edges[:, None, :], (len(faces), 3, 3))
    h1 = COO(len(edges), erow, ecol, local_h1)
    h2_diagonal = np.sum(4 * weights[None, :] / np.sqrt(det), axis=1)
    f, lap = geo.function_and_laplacian(p)
    load_f = np.zeros(n); load_lap = np.zeros(n)
    np.add.at(load_f, faces.ravel(), np.einsum('fq,fq,qa->fa', area, f, bary).ravel())
    np.add.at(load_lap, faces.ravel(), np.einsum('fq,fq,qa->fa', area, lap, bary).ravel())
    return dict(mass=mass, stiff=stiff, h1=h1, h2=h2_diagonal, edges=edges,
                face_edges=face_edges, signs=signs, bary=bary, p=p, area=area,
                load_f=load_f, load_lap=load_lap)


def gradient(values, edges):
    return values[edges[:, 1]] - values[edges[:, 0]]


def gradient_transpose(values, edges, n):
    return np.bincount(edges[:, 1], weights=values, minlength=n) - np.bincount(edges[:, 0], weights=values, minlength=n)


def reconstruction_weights(geo, vertices, faces, points):
    """Intersect the smooth normal fiber with the piecewise flat cut mesh.

    Brute-force setup; returns a three-entry evaluation row per query.
    This is a setup/point-evaluation map, never a state-reset operation.
    """
    tri = vertices[faces]
    a = tri[:, 0]
    v0, v1 = tri[:, 1] - a, tri[:, 2] - a
    normal = np.cross(v0, v1)
    aa, ab, bb = np.sum(v0 * v0, axis=1), np.sum(v0 * v1, axis=1), np.sum(v1 * v1, axis=1)
    det = aa * bb - ab ** 2
    cp = geo.closest(points)
    normals = geo.normal(cp)
    selected, lambdas = [], []
    for p, n in zip(cp, normals):
        denominator = normal @ n
        valid = np.abs(denominator) > 1e-13 * np.linalg.norm(normal, axis=1)
        t = np.full(len(faces), np.inf)
        t[valid] = np.sum(normal[valid] * (a[valid] - p), axis=1) / denominator[valid]
        candidates = np.flatnonzero(valid & (np.abs(t) < .18))
        if not len(candidates):
            raise ValueError('No nearby normal intersection')
        v2 = p + t[candidates, None] * n - a[candidates]
        av, bv = np.sum(v0[candidates] * v2, axis=1), np.sum(v1[candidates] * v2, axis=1)
        l1 = (bb[candidates] * av - ab[candidates] * bv) / det[candidates]
        l2 = (aa[candidates] * bv - ab[candidates] * av) / det[candidates]
        rows = np.stack([1 - l1 - l2, l1, l2], axis=1)
        inside = np.min(rows, axis=1) > -2e-9
        if not np.any(inside):
            raise ValueError('No containing lifted surface cell')
        best = np.flatnonzero(inside)[np.argmin(np.abs(t[candidates[inside]]))]
        selected.append(candidates[best]); lambdas.append(rows[best])
    return np.array(selected), np.array(lambdas)


def evaluate(c, faces, selected, bary):
    return np.sum(c[faces[selected]] * bary, axis=1)


def run_case(kind, resolution, manufactured=True):
    start = time.perf_counter()
    geo = Geometry(kind)
    vertices, faces, grid = cut_mesh(geo, resolution)
    data = assemble(geo, vertices, faces)
    n, ne, nf = len(vertices), len(data['edges']), len(faces)
    edges, fedges, signs = data['edges'], data['face_edges'], data['signs']
    edge_counts = np.bincount(fedges.ravel(), minlength=ne)
    oriented_count = np.bincount(fedges.ravel(), weights=signs.ravel(), minlength=ne)
    assert np.all(edge_counts == 2), 'Surface mesh has a boundary or nonmanifold edge'
    assert np.max(np.abs(oriented_count)) == 0, 'Inconsistent face orientation'
    # Exact integer B1*B0 cancellation, checked face by face.
    integer_defect = 0
    for face_edge, sg in zip(fedges, signs.astype(int)):
        counts = {}
        for edge_id, sign in zip(face_edge, sg):
            a, b = edges[edge_id]
            counts[a] = counts.get(a, 0) - sign
            counts[b] = counts.get(b, 0) + sign
        integer_defect = max(integer_defect, max(map(abs, counts.values())))
    rng = np.random.default_rng(20261027)
    c = rng.normal(size=n)
    mass, stiff, h1 = data['mass'], data['stiff'], data['h1']
    gc = gradient(c, edges)
    factored = gradient_transpose(h1.dot(gc), edges, n)
    relative_factor = np.linalg.norm(factored - stiff.dot(c)) / np.linalg.norm(stiff.dot(c))
    epsilon, dt = .3, .015
    rhs = mass.dot(c) - .5 * dt * epsilon * stiff.dot(c)
    action = lambda x: mass.dot(x) + .5 * dt * epsilon * stiff.dot(x)
    cn, iterations = cg(action, mass.diagonal + .5 * dt * epsilon * stiff.diagonal, rhs, c)
    midpoint = (c + cn) / 2
    energy_res = (cn @ mass.dot(cn) - c @ mass.dot(c)) / (2 * dt) + epsilon * midpoint @ stiff.dot(midpoint)
    energy_scale = abs(epsilon * midpoint @ stiff.dot(midpoint)) + 1
    mass_change = np.ones(n) @ mass.dot(cn - c)
    # Geometry derivative check at interior lifted quadrature locations.
    x = np.einsum('qa,fad->fqd', data['bary'], vertices[faces])[::max(1, nf // 15), 0]
    _, jac = geo.closest(x, derivative=True)
    step = 1e-6
    fd = np.stack([(geo.closest(x + step * np.eye(3)[k]) - geo.closest(x - step * np.eye(3)[k])) / (2 * step)
                   for k in range(3)], axis=-1)
    derivative_error = np.max(np.abs(fd - jac))
    # Reconstruction at actual Cartesian background nodes in a tubular band.
    band = grid[np.abs(geo.level(grid)) < (.18 if kind == 'ellipsoid' else .045)]
    if len(band) > 100:
        band = band[np.linspace(0, len(band) - 1, 100).astype(int)]
    selected, bary = reconstruction_weights(geo, vertices, faces, band)
    p = geo.closest(band)
    nrm = geo.normal(p)
    samples = []
    cp_defect = 0.
    for s in [-.025, 0., .025]:
        rays = p + s * nrm
        sface, sbary = reconstruction_weights(geo, vertices, faces, rays)
        samples.append(evaluate(cn, faces, sface, sbary))
        cp_defect = max(cp_defect, float(np.max(np.abs(geo.closest(rays) - p))))
    can_defect = float(np.max(np.ptp(np.stack(samples), axis=0)))
    # Normal tensor extension / generator intertwining checked on a general surface.
    radial_mass = np.array([[2., 1., 0.], [1., 4., 1.], [0., 1., 2.]]) / 6
    radial_b = np.array([[-1., 1., 0.], [0., -1., 1.]])
    radial_h = np.eye(2)
    radial_a = np.linalg.solve(radial_mass, radial_b.T @ radial_h @ radial_b)
    radial_a1 = radial_b @ np.linalg.solve(radial_mass, radial_b.T @ radial_h)
    def surface_generator(row):
        return cg(mass.dot, mass.diagonal, -epsilon * stiff.dot(row), tol=1e-13)[0]
    arbitrary = rng.normal(size=(3, n))
    gamma = .1
    surface_actions = np.stack([surface_generator(row) for row in arbitrary])
    full_action = surface_actions - gamma * radial_a @ arbitrary
    defect = radial_b @ arbitrary
    defect_action = np.stack([surface_generator(row) for row in defect]) - gamma * radial_a1 @ defect
    tensor_residual = np.linalg.norm(radial_b @ full_action - defect_action) / max(np.linalg.norm(defect_action), 1.)
    # Connectedness, via graph reachability.
    adjacency = [[] for _ in range(n)]
    for a, b in edges:
        adjacency[a].append(b); adjacency[b].append(a)
    reached, stack = {0}, [0]
    while stack:
        for other in adjacency[stack.pop()]:
            if other not in reached:
                reached.add(other); stack.append(other)
    assert len(reached) == n
    lifted_vertices = geo.closest(vertices)
    record = dict(surface=kind, background_cells_per_axis=resolution, vertices=n, edges=ne, faces=nf,
                  euler_characteristic=n - ne + nf, surface_connected=True,
                  every_edge_has_two_faces=True, d1_d0_integer_max_abs=integer_defect,
                  stiffness_factorization_relative_residual=float(relative_factor),
                  minimum_local_h1_topform_mass=float(np.min(data['h2'])),
                  cp_derivative_max_abs_error=float(derivative_error),
                  normal_fiber_cp_max_abs_error=cp_defect,
                  reconstruction_can_max_abs=can_defect,
                  background_reconstruction_rows=len(band),
                  background_reconstruction_nonzeros=3 * len(band),
                  normal_constraint_evolution_relative_residual=float(tensor_residual),
                  cn_energy_identity_relative_residual=float(abs(energy_res) / energy_scale),
                  cn_mass_change=float(mass_change),
                  cn_energy_ratio=float((cn @ mass.dot(cn)) / (c @ mass.dot(c))),
                  cn_pcg_iterations=iterations,
                  scalar_mass_nonzeros=len(mass.vals), scalar_stiffness_nonzeros=len(stiff.vals))
    if manufactured:
        final, dt = .05, .0025
        steps = round(final / dt)
        f0, _ = geo.function_and_laplacian(lifted_vertices)
        c = f0.copy()
        forcing = -data['load_f'] - epsilon * data['load_lap']
        total_iterations = 0
        for j in range(steps):
            forcing_scale = .5 * (np.exp(-j * dt) + np.exp(-(j + 1) * dt))
            rhs = mass.dot(c) - .5 * dt * epsilon * stiff.dot(c) + dt * forcing_scale * forcing
            c, count = cg(lambda x: mass.dot(x) + .5 * dt * epsilon * stiff.dot(x),
                          mass.diagonal + .5 * dt * epsilon * stiff.diagonal, rhs, c)
            total_iterations += count
        approx = np.einsum('fa,qa->fq', c[faces], data['bary'])
        exact, _ = geo.function_and_laplacian(data['p'])
        error = np.sqrt(np.sum(data['area'] * (approx - np.exp(-final) * exact) ** 2))
        physical_edges = lifted_vertices[edges[:, 1]] - lifted_vertices[edges[:, 0]]
        record.update(manufactured_l2_error=float(error), manufactured_time_step=dt,
                      manufactured_final_time=final, manufactured_pcg_total_iterations=total_iterations,
                      max_lifted_chord_edge=float(np.max(np.linalg.norm(physical_edges, axis=1))))
    assert integer_defect == 0
    assert relative_factor < 1e-11
    assert derivative_error < 2e-7
    assert can_defect < 2e-8
    assert tensor_residual < 2e-10
    assert abs(energy_res) / energy_scale < 2e-10
    assert record['cn_energy_ratio'] <= 1 + 1e-10
    record['elapsed_seconds'] = time.perf_counter() - start
    return record


def main():
    records = []
    for kind, resolution in [('ellipsoid', 10), ('ellipsoid', 14), ('ellipsoid', 18), ('torus', 14)]:
        record = run_case(kind, resolution)
        records.append(record)
        print(json.dumps(record), flush=True)
    ellipsoid = records[:3]
    for old, new in zip(ellipsoid, ellipsoid[1:]):
        new['observed_order_using_max_edge'] = float(np.log(old['manufactured_l2_error'] / new['manufactured_l2_error']) /
            np.log(old['max_lifted_chord_edge'] / new['max_lifted_chord_edge']))
    output = dict(scope='Ellipsoid and torus in R3; Cartesian tetrahedral cut-surface Whitney DOFs; exact closest-point lift; 7-point geometry quadrature; no independent Cartesian-node CAN operator.', cases=records)
    Path(__file__).with_name('verification.json').write_text(json.dumps(output, indent=2), encoding='utf-8')
    print('ALL_CHECKS_PASSED', flush=True)


if __name__ == '__main__':
    main()
