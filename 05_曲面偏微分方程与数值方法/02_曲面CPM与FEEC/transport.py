"""Solenoidal surface transport built from a closed discrete flux 1-form.

Adds linear advection to the surface Whitney prototype. Convection matrices
are assembled directly from the closed flux, not skew-symmetrized. On the
torus the flux includes a non-exact circulation representative.
"""
from pathlib import Path
import json
import numpy as np
from prototype import Geometry, cut_mesh, assemble, COO, gradient


def gmres(action, diagonal, rhs, x0, tolerance=2e-12, restart=40, cycles=100):
    x = x0.copy()
    target = tolerance * max(np.linalg.norm(rhs), 1e-14)
    iterations = 0
    for _ in range(cycles):
        residual = (rhs - action(x)) / diagonal
        beta = np.linalg.norm(residual)
        if np.linalg.norm(rhs - action(x)) <= target:
            return x, iterations
        basis = np.zeros((len(rhs), restart + 1))
        h = np.zeros((restart + 1, restart))
        basis[:, 0] = residual / beta
        for j in range(restart):
            work = action(basis[:, j]) / diagonal
            # Reorthogonalize; this is a small verification solver, not a benchmark.
            for _pass in range(2):
                projection = basis[:, :j + 1].T @ work
                h[:j + 1, j] += projection
                work -= basis[:, :j + 1] @ projection
            h[j + 1, j] = np.linalg.norm(work)
            if h[j + 1, j] > 1e-15:
                basis[:, j + 1] = work / h[j + 1, j]
            small_rhs = np.zeros(j + 2); small_rhs[0] = beta
            solution = np.linalg.lstsq(h[:j + 2, :j + 1], small_rhs, rcond=None)[0]
            candidate = x + basis[:, :j + 1] @ solution
            iterations += 1
            if np.linalg.norm(rhs - action(candidate)) <= target:
                return candidate, iterations
            if h[j + 1, j] <= 1e-15:
                break
        x = candidate
    raise RuntimeError('GMRES failed to converge')


def convection(geo, vertices, faces, data):
    p = geo.closest(vertices)
    psi = p[:, 2] + .2 * p[:, 0]
    gradients = np.array([[-1., -1.], [1., 0.], [0., 1.]])
    flux = gradient(psi, data['edges'])
    if geo.kind == 'torus':
        # A closed, non-exact circulation representative; do not call it
        # Hodge harmonic (no co-closed projection has been performed).
        endpoints = p[data['edges']]
        cross = endpoints[:, 0, 0] * endpoints[:, 1, 1] - endpoints[:, 0, 1] * endpoints[:, 1, 0]
        dot = np.sum(endpoints[:, 0, :2] * endpoints[:, 1, :2], axis=1)
        flux += .2 * np.arctan2(cross, dot)
    closed_residual = float(np.max(np.abs(np.sum(data['signs'] * flux[data['face_edges']], axis=1))))
    # Reconstruct the closed Whitney 1-form on each reference triangle.
    # Local closed lowest-order Whitney forms have constant coefficients.
    wcenter = np.stack([(gradients[b] - gradients[a]) / 3 for a, b in [(0, 1), (1, 2), (2, 0)]])
    beta = (data['signs'] * flux[data['face_edges']]) @ wcenter
    # i_v(mu)=beta: v^xi=beta_eta/sqrt(g), v^eta=-beta_xi/sqrt(g).
    adv_derivative = beta[:, 1, None] * gradients[None, :, 0] - beta[:, 0, None] * gradients[None, :, 1]
    local_t = np.broadcast_to(adv_derivative[:, None, :] / 6, (len(faces), 3, 3))
    rows = np.broadcast_to(faces[:, :, None], local_t.shape)
    cols = np.broadcast_to(faces[:, None, :], local_t.shape)
    t = COO(len(vertices), rows, cols, local_t)
    # Assemble C01=(lambda_i, i_v omega_e), so C01*B0=T independently.
    ref_mass = (np.ones((3, 3)) + np.eye(3)) / 24
    local_c = np.empty_like(local_t)
    for edge, (a, b) in enumerate([(0, 1), (1, 2), (2, 0)]):
        local_c[:, :, edge] = (ref_mass[:, a][None, :] * adv_derivative[:, b, None]
                              - ref_mass[:, b][None, :] * adv_derivative[:, a, None])
    local_c *= data['signs'][:, None, :]
    # Test exactness by constructing a potential on a spanning tree.
    adjacency = [[] for _ in range(len(vertices))]
    for edge_id, (a, b) in enumerate(data['edges']):
        adjacency[a].append((b, flux[edge_id])); adjacency[b].append((a, -flux[edge_id]))
    potential = np.full(len(vertices), np.nan); potential[0] = 0.
    stack = [0]
    while stack:
        a = stack.pop()
        for b, value in adjacency[a]:
            if np.isnan(potential[b]):
                potential[b] = potential[a] + value; stack.append(b)
    nonexact_residual = float(np.max(np.abs(flux - gradient(potential, data['edges']))))
    return t, local_c, closed_residual, nonexact_residual


def run(kind):
    geo = Geometry(kind)
    vertices, faces, _ = cut_mesh(geo, 10)
    data = assemble(geo, vertices, faces)
    t, local_c, closed_residual, nonexact_residual = convection(geo, vertices, faces, data)
    n = len(vertices)
    rng = np.random.default_rng(20261027)
    c = rng.normal(size=n)
    # Compare T with its explicitly assembled transpose without densifying.
    tt = COO(n, t.cols, t.rows, t.vals)
    skew = np.max(np.abs(t.vals + tt.vals))
    constant = np.max(np.abs(t.dot(np.ones(n))))
    mass_constant = np.max(np.abs(tt.dot(np.ones(n))))
    edge_difference = gradient(c, data['edges'])
    local_action = np.einsum('fie,fe->fi', local_c, edge_difference[data['face_edges']])
    contraction_action = np.zeros(n)
    np.add.at(contraction_action, faces.ravel(), local_action.ravel())
    contraction_residual = np.linalg.norm(contraction_action - t.dot(c)) / np.linalg.norm(t.dot(c))
    mass, stiff = data['mass'], data['stiff']
    epsilon, dt = .03, .01
    operator = lambda x: t.dot(x) + epsilon * stiff.dot(x)
    action = lambda x: mass.dot(x) + .5 * dt * operator(x)
    rhs = mass.dot(c) - .5 * dt * operator(c)
    new, count = gmres(action, mass.diagonal + .5 * dt * epsilon * stiff.diagonal, rhs, c)
    middle = (new + c) / 2
    energy = (new @ mass.dot(new) - c @ mass.dot(c)) / (2 * dt) + epsilon * middle @ stiff.dot(middle)
    scale = 1 + abs(epsilon * middle @ stiff.dot(middle))
    record = dict(surface=kind, vertices=n, edges=len(data['edges']), faces=len(faces),
                  discrete_flux_closed_max_abs=closed_residual,
                  spanning_tree_potential_exactness_defect=nonexact_residual,
                  advection_skew_max_abs=float(skew),
                  advection_constant_max_abs=float(constant),
                  advection_mass_conservation_max_abs=float(mass_constant),
                  contraction_factorization_relative_residual=float(contraction_residual),
                  cn_energy_identity_relative_residual=float(abs(energy) / scale),
                  cn_mass_change=float(np.ones(n) @ mass.dot(new - c)),
                  cn_energy_ratio=float((new @ mass.dot(new)) / (c @ mass.dot(c))),
                  gmres_iterations=count, epsilon=epsilon, dt=dt,
                  scalar_advection_nonzeros=len(t.vals))
    assert skew < 1e-12
    assert closed_residual < 1e-12
    if kind == 'torus':
        assert nonexact_residual > 1.
    assert constant < 1e-12 and mass_constant < 1e-12
    assert contraction_residual < 1e-12
    assert abs(energy) / scale < 1e-9
    assert record['cn_energy_ratio'] <= 1 + 1e-10
    return record


if __name__ == '__main__':
    cases = [run('ellipsoid'), run('torus')]
    report = dict(scope='Solenoidal velocity from closed discrete Whitney fluxes; torus includes non-exact circulation; scalar advection-diffusion structure checks; no arbitrary-velocity or advection-dominated accuracy theorem.', cases=cases)
    Path(__file__).with_name('transport-verification.json').write_text(json.dumps(report, indent=2), encoding='utf-8')
    print(json.dumps(report, indent=2))
