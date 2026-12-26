"""A provably bounded low-order control, not the final high-order scheme.

Uses lumped mass plus symmetric graph viscosity B0^T diag(nu) B0.
Crank-Nicolson obeys a discrete maximum principle only under the stated
step restriction. Spatial accuracy and the energy norm differ from the
consistent-mass central method; neither change is hidden.
"""
from pathlib import Path
import json
import time
import numpy as np
from prototype import Geometry, cut_mesh, assemble, COO
from mesh_quality import cleanup
from accuracy_cost import rotation_matrix, profile, l2_error, gmres


def graph_viscosity(data, transport, epsilon):
    stiff = data['stiff']; n = stiff.n; edges = data['edges']
    keys_k = stiff.rows * n + stiff.cols
    keys_t = transport.rows * n + transport.cols
    a, b = edges[:, 0], edges[:, 1]
    ab = a * n + b; ba = b * n + a
    aab = transport.vals[np.searchsorted(keys_t, ab)] + epsilon * stiff.vals[np.searchsorted(keys_k, ab)]
    aba = transport.vals[np.searchsorted(keys_t, ba)] + epsilon * stiff.vals[np.searchsorted(keys_k, ba)]
    nu = np.maximum(0., np.maximum(aab, aba))
    rows = np.concatenate([a, b, a, b]); cols = np.concatenate([b, a, a, b])
    vals = np.concatenate([-nu, -nu, nu, nu])
    diffusion = COO(n, rows, cols, vals)
    return diffusion, nu, max(float(np.max(aab - nu)), float(np.max(aba - nu)))


def run_case(case, name, epsilon, requested_dt=.02, final=1.):
    geo, vertices, faces, data, transport = case
    n = len(vertices)
    lumped = data['mass'].dot(np.ones(n))
    stiff = data['stiff']
    viscosity, nu, offdiagonal_max = graph_viscosity(data, transport, epsilon)
    adiag = transport.diagonal + epsilon * stiff.diagonal + viscosity.diagonal
    bound = float(2 * np.min(lumped[adiag > 0] / adiag[adiag > 0]))
    steps = int(np.ceil(final / min(requested_dt, .95 * bound))); dt = final / steps
    c = profile(geo.closest(vertices), geo, 0., name)
    initial_min, initial_max = float(np.min(c)), float(np.max(c))
    minimum, maximum = initial_min, initial_max
    initial_mass = float(lumped @ c)
    initial_energy = float(.5 * np.sum(lumped * c * c))
    previous_energy = initial_energy
    op = lambda x: transport.dot(x) + epsilon * stiff.dot(x) + viscosity.dot(x)
    action = lambda x: lumped * x + .5 * dt * op(x)
    diag = lumped + .5 * dt * adiag
    energy_residual, total_iterations = 0., 0
    start = time.perf_counter()
    for _ in range(steps):
        rhs = lumped * c - .5 * dt * op(c)
        new, count, _ = gmres(action, diag, rhs, c, tolerance=5e-13)
        middle = (new + c) / 2
        energy = float(.5 * np.sum(lumped * new * new))
        physical_dissipation = float(epsilon * middle @ stiff.dot(middle))
        numerical_dissipation = float(middle @ viscosity.dot(middle))
        residual = (energy - previous_energy) / dt + physical_dissipation + numerical_dissipation
        energy_residual = max(energy_residual, abs(residual) / (1 + physical_dissipation + numerical_dissipation))
        previous_energy = energy; c = new
        minimum, maximum = min(minimum, float(np.min(c))), max(maximum, float(np.max(c)))
        total_iterations += count
    elapsed = time.perf_counter() - start
    record = dict(profile=name, epsilon=epsilon, spatial_variant='lumped_mass_graph_viscosity_low_order',
                  energy_norm='lumped_mass', initial_min=initial_min, initial_max=initial_max,
                  final_min=float(np.min(c)), final_max=float(np.max(c)),
                  all_steps_min=minimum, all_steps_max=maximum, dt=dt, steps=steps,
                  maximum_principle_dt_upper_bound=bound,
                  max_corrected_offdiagonal=offdiagonal_max,
                  minimum_graph_weight=float(np.min(nu)),
                  initial_energy=initial_energy, final_energy=previous_energy,
                  energy_identity_relative_residual=energy_residual,
                  mass_change=float(lumped @ c - initial_mass),
                  total_iterations=total_iterations, integration_seconds=elapsed)
    if epsilon == 0:
        record['final_l2_error_exact_rigid_rotation'] = l2_error(c, faces, data, geo, final, name)
    assert offdiagonal_max < 1e-12
    assert minimum >= initial_min - 2e-10 and maximum <= initial_max + 2e-10
    assert energy_residual < 2e-9
    assert abs(record['mass_change']) < 1e-9
    return record


if __name__ == '__main__':
    geo = Geometry('torus')
    vertices, faces, _ = cut_mesh(geo, 10)
    start = time.perf_counter(); vertices, faces, cleaning = cleanup(geo, vertices, faces)
    cleaning_seconds = time.perf_counter() - start
    data = assemble(geo, vertices, faces)
    transport, closure = rotation_matrix(geo, vertices, faces, data)
    case = geo, vertices, faces, data, transport
    cases = []
    for name in ['smooth', 'gaussian', 'patch']:
        for epsilon in [0., 1e-6]:
            result = run_case(case, name, epsilon)
            cases.append(result); print(json.dumps(result), flush=True)
    report = dict(scope='Low-order bounded reference on cleaned Cartesian-cut torus; positive coefficients and CN bound prove a maximum principle for this variant, not for the original consistent-mass method. No high-order or unconditional boundedness claim.',
                  vertices=len(vertices), faces=len(faces), cleanup_seconds=cleaning_seconds,
                  closed_flux_max_abs=closure, cases=cases)
    Path(__file__).with_name('bounded-control-verification.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    print('BOUNDED_CONTROL_CHECKS_PASSED', flush=True)
