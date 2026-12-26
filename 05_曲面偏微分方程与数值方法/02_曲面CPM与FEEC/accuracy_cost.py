"""Accuracy, boundedness, and prototype cost audit for the surface method.

Torus reference problem is exact rigid rotation in R3. The discrete velocity
is reconstructed from commuting-interpolated closed flux edge integrals.
Timings measure this NumPy prototype only; no CPM speedup is claimed.
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
from pathlib import Path
import json
import time
import numpy as np
from prototype import Geometry, cut_mesh, assemble, COO, reconstruction_weights, evaluate


def gmres(action, diagonal, rhs, initial, tolerance=2e-11, restart=40, maximum=4000):
    """Left Jacobi GMRES with Givens updates and true-residual acceptance."""
    x = initial.copy()
    goal = tolerance * max(np.linalg.norm(rhs), 1e-14)
    iterations, actions = 0, 0
    while iterations < maximum:
        true_residual = rhs - action(x); actions += 1
        if np.linalg.norm(true_residual) <= goal:
            return x, iterations, actions
        residual = true_residual / diagonal
        beta = np.linalg.norm(residual)
        v = np.zeros((len(x), restart + 1))
        h = np.zeros((restart + 1, restart))
        cosine = np.zeros(restart); sine = np.zeros(restart)
        g = np.zeros(restart + 1); g[0] = beta
        v[:, 0] = residual / beta
        for j in range(restart):
            work = action(v[:, j]) / diagonal; actions += 1
            for _ in range(2):
                projection = v[:, :j + 1].T @ work
                h[:j + 1, j] += projection
                work -= v[:, :j + 1] @ projection
            h[j + 1, j] = np.linalg.norm(work)
            breakdown = h[j + 1, j] <= 1e-15
            if not breakdown:
                v[:, j + 1] = work / h[j + 1, j]
            for k in range(j):
                a, b = h[k, j], h[k + 1, j]
                h[k, j] = cosine[k] * a + sine[k] * b
                h[k + 1, j] = -sine[k] * a + cosine[k] * b
            norm = np.hypot(h[j, j], h[j + 1, j])
            cosine[j], sine[j] = h[j, j] / norm, h[j + 1, j] / norm
            h[j, j], h[j + 1, j] = norm, 0.
            g[j], g[j + 1] = cosine[j] * g[j], -sine[j] * g[j]
            iterations += 1
            # The preconditioned residual is only a trigger; accept true residual.
            check = abs(g[j + 1]) * np.max(diagonal) <= goal or j + 1 == restart or breakdown
            if check:
                y = np.linalg.solve(h[:j + 1, :j + 1], g[:j + 1])
                candidate = x + v[:, :j + 1] @ y
                tr = rhs - action(candidate); actions += 1
                if np.linalg.norm(tr) <= goal:
                    return candidate, iterations, actions
                if j + 1 == restart or breakdown:
                    x = candidate
                    break
    raise RuntimeError('Audit GMRES did not converge')


def rigid_rotation_flux(geo, vertices, data):
    p = geo.closest(vertices)
    rho = np.linalg.norm(p[:, :2], axis=1)
    theta = np.arctan2(p[:, 2], rho - geo.major)
    edges = data['edges']
    delta = theta[edges[:, 1]] - theta[edges[:, 0]]
    delta = np.arctan2(np.sin(delta), np.cos(delta))
    # mu=r*(R+r*cos(theta))*dphi wedge dtheta, v=partial_phi.
    flux = geo.minor * geo.major * delta
    flux += geo.minor ** 2 * (np.sin(theta[edges[:, 1]]) - np.sin(theta[edges[:, 0]]))
    local_flux = data['signs'] * flux[data['face_edges']]
    gradients = np.array([[-1., -1.], [1., 0.], [0., 1.]])
    center_forms = np.stack([(gradients[b] - gradients[a]) / 3 for a, b in [(0, 1), (1, 2), (2, 0)]])
    beta = local_flux @ center_forms
    derivative = beta[:, 1, None] * gradients[None, :, 0] - beta[:, 0, None] * gradients[None, :, 1]
    return flux, derivative, float(np.max(np.abs(local_flux.sum(axis=1))))


def rotation_matrix(geo, vertices, faces, data):
    flux, derivative, closure = rigid_rotation_flux(geo, vertices, data)
    local = np.broadcast_to(derivative[:, None, :] / 6, (len(faces), 3, 3))
    rows = np.broadcast_to(faces[:, :, None], local.shape)
    cols = np.broadcast_to(faces[:, None, :], local.shape)
    return COO(len(vertices), rows, cols, local), closure


def profile(points, geo, time_value, name):
    rho = np.linalg.norm(points[..., :2], axis=-1)
    phi = np.arctan2(points[..., 1], points[..., 0]) - time_value
    theta = np.arctan2(points[..., 2], rho - geo.major)
    if name == 'smooth':
        return 1 + .25 * np.cos(2 * phi) * np.cos(theta) + .15 * np.sin(3 * phi) * np.sin(2 * theta)
    if name == 'gaussian':
        return np.exp(7 * (np.cos(phi) - 1) + 4 * (np.cos(theta) - 1))
    if name == 'patch':
        wrapped_phi = np.arctan2(np.sin(phi), np.cos(phi))
        return ((np.abs(wrapped_phi) < .7) & (np.abs(theta) < .9)).astype(float)
    raise ValueError(name)


def l2_error(c, faces, data, geo, t, name):
    numerical = np.einsum('fa,qa->fq', c[faces], data['bary'])
    reference = profile(data['p'], geo, t, name)
    return float(np.sqrt(np.sum(data['area'] * (numerical - reference) ** 2)))


def regular_torus_mesh(geo, nphi, ntheta):
    phi, theta = np.meshgrid(np.arange(nphi) * 2 * np.pi / nphi, np.arange(ntheta) * 2 * np.pi / ntheta, indexing='ij')
    radius = geo.major + geo.minor * np.cos(theta)
    vertices = np.stack([radius * np.cos(phi), radius * np.sin(phi), geo.minor * np.sin(theta)], axis=-1).reshape(-1, 3)
    faces = []
    for i in range(nphi):
        for j in range(ntheta):
            a = i * ntheta + j
            b = ((i + 1) % nphi) * ntheta + j
            c = ((i + 1) % nphi) * ntheta + (j + 1) % ntheta
            d = i * ntheta + (j + 1) % ntheta
            faces += [[a, b, c], [a, c, d]]
    return vertices, np.array(faces)


def geometry_diagnostics(geo, vertices, faces, data):
    tri = vertices[faces]
    sides2 = np.sum((tri - np.roll(tri, -1, axis=1)) ** 2, axis=-1)
    area2 = np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)
    quality = 2 * np.sqrt(3) * area2 / np.sum(sides2, axis=1)
    _, derivative, _ = rigid_rotation_flux(geo, vertices, data)
    _, weights = __import__('prototype').quadrature()
    x = np.einsum('qa,fad->fqd', data['bary'], tri)
    p, cpjac = geo.closest(x, derivative=True)
    affine = np.stack([tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]], axis=-1)
    jac = np.matmul(cpjac, affine[:, None])
    sqrtg = data['area'] / weights[None, :]
    gradients = np.array([[-1., -1.], [1., 0.], [0., 1.]])
    # derivative_j=beta_eta*lambda_j,xi-beta_xi*lambda_j,eta.
    beta_eta, minus_beta_xi = derivative[:, 1], derivative[:, 2]
    contra = np.stack([beta_eta, minus_beta_xi], axis=-1)[:, None] / sqrtg[..., None]
    approximate_velocity = np.einsum('fqdi,fqi->fqd', jac, contra)
    exact_velocity = np.stack([-p[..., 1], p[..., 0], np.zeros(p.shape[:-1])], axis=-1)
    error = np.linalg.norm(approximate_velocity - exact_velocity, axis=-1)
    lump = data['mass'].dot(np.ones(len(vertices)))
    return dict(minimum_triangle_quality=float(np.min(quality)), median_triangle_quality=float(np.median(quality)),
                minimum_lumped_vertex_mass=float(np.min(lump)), median_lumped_vertex_mass=float(np.median(lump)),
                maximum_reconstructed_velocity=float(np.max(np.linalg.norm(approximate_velocity, axis=-1))),
                reconstructed_velocity_max_abs_error=float(np.max(error)),
                reconstructed_velocity_l2_error=float(np.sqrt(np.sum(data['area'] * error ** 2))))


def make_case(resolution, lookup=True, regular=None):
    start = time.perf_counter()
    geo = Geometry('torus')
    if regular is None:
        vertices, faces, grid = cut_mesh(geo, resolution)
    else:
        vertices, faces = regular_torus_mesh(geo, *regular)
        grid = vertices
    mesh_time = time.perf_counter() - start
    start = time.perf_counter(); data = assemble(geo, vertices, faces)
    assembly_time = time.perf_counter() - start
    start = time.perf_counter(); transport, closure = rotation_matrix(geo, vertices, faces, data)
    transport_time = time.perf_counter() - start
    points = grid[np.abs(geo.level(grid)) < .045] if lookup else np.empty((0, 3))
    if len(points) > 300:
        points = points[np.linspace(0, len(points) - 1, 300).astype(int)]
    start = time.perf_counter()
    if lookup:
        selected, weights = reconstruction_weights(geo, vertices, faces, points)
    else:
        selected, weights = np.empty(0, dtype=int), np.empty((0, 3))
    lookup_time = time.perf_counter() - start
    c = profile(geo.closest(vertices), geo, 0., 'smooth')
    evaluation_times = []
    for _ in range(5):
        start = time.perf_counter()
        for _repeat in range(100):
            evaluate(c, faces, selected, weights)
        evaluation_times.append((time.perf_counter() - start) / 100)
    cost = dict(resolution=resolution, mesh_type='cut' if regular is None else 'regular_parametric_diagnostic',
                surface_vertices=len(vertices), faces=len(faces),
                mass_nonzeros=len(data['mass'].vals), stiffness_nonzeros=len(data['stiff'].vals),
                transport_nonzeros=len(transport.vals), background_query_count=len(points),
                reconstruction_nonzeros=3 * len(points), mesh_setup_seconds=mesh_time,
                metric_mass_whitney_stiffness_assembly_seconds=assembly_time,
                transport_assembly_seconds=transport_time,
                reconstruction_bruteforce_setup_seconds=lookup_time,
                background_evaluation_seconds_median=float(np.median(evaluation_times)),
                closed_flux_max_abs=closure)
    cost.update(geometry_diagnostics(geo, vertices, faces, data))
    return geo, vertices, faces, data, transport, cost


def integrate(case, name, epsilon, requested_dt, final=1.):
    geo, vertices, faces, data, transport, _ = case
    mass, stiff = data['mass'], data['stiff']
    c = profile(geo.closest(vertices), geo, 0., name)
    initial_error = l2_error(c, faces, data, geo, 0., name)
    initial_mass = float(np.ones(len(c)) @ mass.dot(c))
    initial_energy = float(.5 * c @ mass.dot(c))
    steps = int(np.ceil(final / requested_dt)); dt = final / steps
    diagonal = mass.diagonal + .5 * dt * epsilon * stiff.diagonal
    operator = lambda x: transport.dot(x) + epsilon * stiff.dot(x)
    action = lambda x: mass.dot(x) + .5 * dt * operator(x)
    minimum, maximum = float(np.min(c)), float(np.max(c))
    max_energy_residual = 0.; energy_increase = 0.
    total_iterations, total_actions = 0, 0
    previous_energy = initial_energy
    start = time.perf_counter()
    for _ in range(steps):
        rhs = mass.dot(c) - .5 * dt * operator(c)
        new, count, actions = gmres(action, diagonal, rhs, c)
        midpoint = (new + c) / 2
        current_energy = float(.5 * new @ mass.dot(new))
        dissipation = float(epsilon * midpoint @ stiff.dot(midpoint))
        residual = (current_energy - previous_energy) / dt + dissipation
        max_energy_residual = max(max_energy_residual, abs(residual) / (1 + abs(dissipation)))
        energy_increase = max(energy_increase, current_energy - previous_energy)
        previous_energy = current_energy
        c = new
        minimum, maximum = min(minimum, float(np.min(c))), max(maximum, float(np.max(c)))
        total_iterations += count; total_actions += actions
    elapsed = time.perf_counter() - start
    record = dict(profile=name, epsilon=epsilon, dt=dt, steps=steps,
                  initial_l2_interpolation_error=initial_error,
                  final_nodal_min=float(np.min(c)), final_nodal_max=float(np.max(c)),
                  all_steps_nodal_min=minimum, all_steps_nodal_max=maximum,
                  initial_energy=initial_energy, final_energy=previous_energy,
                  relative_energy_change=float((previous_energy - initial_energy) / max(initial_energy, 1e-30)),
                  max_step_energy_increase=energy_increase,
                  max_cn_energy_identity_relative_residual=max_energy_residual,
                  mass_change=float(np.ones(len(c)) @ mass.dot(c) - initial_mass),
                  total_iterations=total_iterations, total_operator_actions=total_actions,
                  mean_iterations_per_step=total_iterations / steps,
                  solve_and_diagnostics_seconds=elapsed,
                  mean_solve_and_diagnostics_seconds_per_step=elapsed / steps)
    if epsilon == 0:
        record['final_l2_error_exact_rigid_rotation'] = l2_error(c, faces, data, geo, final, name)
    else:
        record['final_l2_distance_to_inviscid_rotation_NOT_exact_diffusive_error'] = l2_error(c, faces, data, geo, final, name)
    assert max_energy_residual < 2e-8
    assert abs(record['mass_change']) < 2e-7
    return record


def time_reference(case):
    """Dense exact semidiscrete reference on a small mesh; not a production solver."""
    geo, vertices, faces, data, transport, _ = case
    n = len(vertices)
    m = np.zeros((n, n)); t = np.zeros((n, n))
    m[data['mass'].rows, data['mass'].cols] = data['mass'].vals
    t[transport.rows, transport.cols] = transport.vals
    chol = np.linalg.cholesky(m)
    transformed = np.linalg.solve(chol, t)
    transformed = np.linalg.solve(chol, transformed.T).T
    hermitian = 1j * .5 * (transformed - transformed.T)
    eigenvalues, eigenvectors = np.linalg.eigh(hermitian)
    c0 = profile(geo.closest(vertices), geo, 0., 'smooth')
    y0 = chol.T @ c0
    final = 1.
    exact_y = eigenvectors @ (np.exp(1j * eigenvalues * final) * (eigenvectors.conj().T @ y0))
    imaginary = float(np.max(np.abs(exact_y.imag)))
    exact = np.linalg.solve(chol.T, exact_y.real)
    entries = []
    for steps in [5, 10, 20, 40, 80, 160]:
        dt = final / steps
        update = np.linalg.solve(m + .5 * dt * t, m - .5 * dt * t)
        c = c0.copy()
        for _ in range(steps):
            c = update @ c
        error = float(np.sqrt((c - exact) @ m @ (c - exact)))
        row = dict(dt=dt, steps=steps, exact_semidiscrete_mass_norm_error=error)
        if entries:
            row['observed_order'] = float(np.log2(entries[-1]['exact_semidiscrete_mass_norm_error'] / error))
        entries.append(row)
    return dict(surface_vertices=n, reference='Hermitian eigendecomposition of mass-scaled skew advection',
                imaginary_reference_max_abs=imaginary,
                largest_mass_scaled_advection_frequency=float(np.max(np.abs(eigenvalues))),
                original_transformed_skew_defect=float(np.max(np.abs(transformed + transformed.T))),
                entries=entries)


def main():
    report = dict(scope='Exact rigid rotation of a genuine two-dimensional torus in R3. Independent DOFs on lifted surface vertices. Positive-epsilon inviscid reference is explicitly NOT an exact diffusive solution. NumPy prototype costs, no CPM timing comparison.', setups=[], spatial=[], boundedness=[], regular_diagnostics=[])
    path = Path(__file__).with_name('accuracy-cost-verification.json')
    def save():
        path.write_text(json.dumps(report, indent=2), encoding='utf-8')
    for resolution in [10, 14, 18]:
        case = make_case(resolution)
        report['setups'].append(case[-1])
        entry = integrate(case, 'smooth', 0., .01)
        entry['resolution'] = resolution; entry['surface_vertices'] = len(case[1])
        report['spatial'].append(entry)
        save(); print(json.dumps(dict(stage='smooth_spatial', n=len(case[1]), error=entry['final_l2_error_exact_rigid_rotation'], minimum=entry['all_steps_nodal_min'], maximum=entry['all_steps_nodal_max'])), flush=True)
        if resolution == 10:
            for name in ['gaussian', 'patch']:
                for epsilon in [0., 1e-6, 1e-3]:
                    for dt in [.02, .1, .2]:
                        entry = integrate(case, name, epsilon, dt)
                        report['boundedness'].append(entry)
                        save(); print(json.dumps(dict(stage='boundedness', profile=name, epsilon=epsilon, dt=dt, minimum=entry['all_steps_nodal_min'], maximum=entry['all_steps_nodal_max'])), flush=True)
    for size in [(48, 24), (64, 40), (96, 44)]:
        case = make_case(0, lookup=False, regular=size)
        entry = integrate(case, 'smooth', 0., .01)
        report['regular_diagnostics'].append(dict(setup=case[-1], integration=entry))
        save(); print(json.dumps(dict(stage='regular_diagnostic', size=size, error=entry['final_l2_error_exact_rigid_rotation'], minimum=entry['all_steps_nodal_min'], maximum=entry['all_steps_nodal_max'])), flush=True)
    small = make_case(8, lookup=False)
    report['time_reference'] = time_reference(small)
    report['regular_time_reference'] = time_reference(make_case(0, lookup=False, regular=(24, 12)))
    save()
    print(json.dumps(dict(stage='time_reference', result=report['time_reference'])), flush=True)
    print('ACCURACY_COST_AUDIT_COMPLETED', flush=True)


if __name__ == '__main__':
    main()
