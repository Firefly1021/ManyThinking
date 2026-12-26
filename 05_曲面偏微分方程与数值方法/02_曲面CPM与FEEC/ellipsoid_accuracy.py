"""High-Peclet manufactured advection-diffusion on a true ellipsoid.

Exact smooth velocity is grad(z+.2x) cross n; the computed matrix uses its
closed Whitney flux interpolation. Source uses the continuous velocity,
so velocity approximation error is included rather than manufactured away.
"""
from pathlib import Path
import json
import time
import numpy as np
from prototype import Geometry, cut_mesh, assemble
from transport import convection
from accuracy_cost import gmres


def run(resolution):
    start = time.perf_counter()
    geo = Geometry('ellipsoid')
    vertices, faces, grid = cut_mesh(geo, resolution)
    mesh_seconds = time.perf_counter() - start
    start = time.perf_counter(); data = assemble(geo, vertices, faces)
    assembly_seconds = time.perf_counter() - start
    start = time.perf_counter(); transport, _, closure, _ = convection(geo, vertices, faces, data)
    transport_seconds = time.perf_counter() - start
    p = data['p']; normal = geo.normal(p)
    exact_velocity = np.cross(np.broadcast_to(np.array([.2, 0., 1.]), p.shape), normal)
    gradf = np.stack([.2 * p[..., 1], .2 * p[..., 0], np.ones(p.shape[:-1])], axis=-1)
    vf = np.sum(exact_velocity * gradf, axis=-1)
    load_adv = np.zeros(len(vertices))
    np.add.at(load_adv, faces.ravel(), np.einsum('fq,fq,qa->fa', data['area'], vf, data['bary']).ravel())
    mass, stiff = data['mass'], data['stiff']
    exact_f, _ = geo.function_and_laplacian(p)
    nodal_f, _ = geo.function_and_laplacian(geo.closest(vertices))
    cases = []
    for epsilon in [1e-6]:
        for dt in [.005, .025]:
            final = .2; steps = round(final / dt)
            forcing = -data['load_f'] + load_adv - epsilon * data['load_lap']
            op = lambda c: transport.dot(c) + epsilon * stiff.dot(c)
            action = lambda c: mass.dot(c) + .5 * dt * op(c)
            diagonal = mass.diagonal + .5 * dt * epsilon * stiff.diagonal
            c = nodal_f.copy(); total = 0; max_residual = 0.
            start = time.perf_counter()
            for j in range(steps):
                avg_force = .5 * (np.exp(-j * dt) + np.exp(-(j + 1) * dt)) * forcing
                rhs = mass.dot(c) - .5 * dt * op(c) + dt * avg_force
                new, iterations, _ = gmres(action, diagonal, rhs, c)
                middle = .5 * (new + c)
                residual = (.5 * new @ mass.dot(new) - .5 * c @ mass.dot(c)) / dt
                residual += epsilon * middle @ stiff.dot(middle) - middle @ avg_force
                max_residual = max(max_residual, abs(residual) / (1 + abs(middle @ avg_force)))
                c = new; total += iterations
            elapsed = time.perf_counter() - start
            approximation = np.einsum('fa,qa->fq', c[faces], data['bary'])
            error = np.sqrt(np.sum(data['area'] * (approximation - np.exp(-final) * exact_f) ** 2))
            row = dict(epsilon=epsilon, dt=dt, final_time=final, steps=steps, l2_error=float(error),
                       final_nodal_min=float(np.min(c)), final_nodal_max=float(np.max(c)),
                       forced_energy_identity_relative_residual=float(max_residual),
                       iterations=total, mean_iterations_per_step=total / steps,
                       integration_seconds=elapsed)
            assert max_residual < 2e-8
            cases.append(row)
    record = dict(resolution=resolution, vertices=len(vertices), faces=len(faces),
                  closed_flux_max_abs=closure, mesh_seconds=mesh_seconds,
                  geometry_whitney_assembly_seconds=assembly_seconds,
                  transport_assembly_seconds=transport_seconds, cases=cases)
    print(json.dumps(record), flush=True)
    return record


if __name__ == '__main__':
    results = [run(n) for n in [10, 14, 18]]
    report = dict(scope='Ellipsoid, exact u=e^-t(z+.2xy), exact continuous divergence-free velocity and exact source; includes discrete-velocity approximation; raw Cartesian cut mesh; epsilon=1e-6.', cases=results)
    Path(__file__).with_name('ellipsoid-accuracy-verification.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
