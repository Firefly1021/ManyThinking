"""Circle/tubular-product FEEC structural prototype; NumPy only.

Uses angular/radial product DOFs, NOT independent Cartesian-grid DOFs.
No spatial convergence theorem or general-surface algorithm is claimed.
"""
from pathlib import Path
import json
import numpy as np


def periodic_complex(n):
    h = 2 * np.pi / n
    b = np.zeros((n, n))
    m = np.zeros((n, n))
    for j in range(n):
        k = (j + 1) % n
        b[j, j], b[j, k] = -1, 1
        m[j, j] += h / 3
        m[k, k] += h / 3
        m[j, k] += h / 6
        m[k, j] += h / 6
    h1 = np.eye(n) / h
    k = b.T @ h1 @ b
    return b, m, h1, k


def interval_complex(nodes):
    n = len(nodes)
    b = np.zeros((n - 1, n))
    m = np.zeros((n, n))
    for j, step in enumerate(np.diff(nodes)):
        b[j, j], b[j, j + 1] = -1, 1
        m[j:j + 2, j:j + 2] += step / 6 * np.array([[2., 1.], [1., 2.]])
    h1 = np.diag(1 / np.diff(nodes))
    k = b.T @ h1 @ b
    return b, m, h1, k


def mass_norm(x, mass):
    return float(np.sqrt(max(0., x @ mass @ x)))


def l2_error(c, time, epsilon):
    n = len(c)
    step = 2 * np.pi / n
    points, weights = np.polynomial.legendre.leggauss(8)
    xi, weights = (points + 1) / 2, weights / 2
    theta = step * (np.arange(n)[:, None] + xi[None, :])
    approx = (1 - xi) * c[:, None] + xi * np.roll(c, -1)[:, None]
    exact = np.exp(-epsilon * time) * np.cos(theta)
    exact += .25 * np.exp(-4 * epsilon * time) * np.sin(2 * theta)
    return float(np.sqrt(step * np.sum(weights * (approx - exact) ** 2)))


def main():
    rng = np.random.default_rng(20261027)
    nt = 24
    radial = np.array([-.2, -.13, -.02, .09, .2])
    nr = len(radial)
    epsilon, gamma = .3, .1
    bt, mt, ht, kt = periodic_complex(nt)
    br, mr, hr, kr = interval_complex(radial)
    at, ar = np.linalg.solve(mt, kt), np.linalg.solve(mr, kr)
    ar1 = br @ np.linalg.solve(mr, br.T @ hr)
    e = np.kron(np.ones((nr, 1)), np.eye(nt))
    dnormal = np.kron(br, np.eye(nt))
    d0 = np.vstack([np.kron(np.eye(nr), bt), dnormal])
    d1 = np.hstack([-np.kron(br, np.eye(nt)), np.kron(np.eye(nr - 1), bt)])
    mass = np.kron(mr, mt)
    stiff = epsilon * np.kron(mr, kt) + gamma * np.kron(kr, mt)
    generator = -epsilon * np.kron(np.eye(nr), at) - gamma * np.kron(ar, np.eye(nt))
    defect_generator = -epsilon * np.kron(np.eye(nr - 1), at) - gamma * np.kron(ar1, np.eye(nt))
    tau = .07
    c = rng.normal(size=nt)
    u = e @ c
    u_next = np.linalg.solve(mass + tau / 2 * stiff, (mass - tau / 2 * stiff) @ u)
    c_next = np.linalg.solve(mt + tau * epsilon / 2 * kt, (mt - tau * epsilon / 2 * kt) @ c)
    midpoint = (u_next + u) / 2
    energy_residual = (u_next @ mass @ u_next - u @ mass @ u) / (2 * tau)
    energy_residual += midpoint @ stiff @ midpoint
    # Check energy stability for an initial state containing normal variation too.
    v = rng.normal(size=nr * nt)
    v_next = np.linalg.solve(mass + tau / 2 * stiff, (mass - tau / 2 * stiff) @ v)
    # Eigenvalues in mass-orthonormal coordinates.
    chol = np.linalg.cholesky(mass)
    sym = np.linalg.solve(chol, stiff)
    sym = np.linalg.solve(chol, sym.T).T
    lambdas = np.linalg.eigvalsh((sym + sym.T) / 2)
    structure = {
        'angular_nodes': nt, 'radial_nodes': nr,
        'full_scalar_dofs': nr * nt, 'can_dofs': nt,
        'normal_constraint_rank': int(np.linalg.matrix_rank(dnormal)),
        'd1_d0_max_abs': float(np.max(np.abs(d1 @ d0))),
        'normal_extension_max_abs': float(np.max(np.abs(dnormal @ e))),
        'generator_intertwining_max_abs': float(np.max(np.abs(generator @ e + epsilon * e @ at))),
        'constraint_intertwining_max_abs': float(np.max(np.abs(dnormal @ generator - defect_generator @ dnormal))),
        'cn_full_vs_reduced_max_abs': float(np.max(np.abs(u_next - e @ c_next))),
        'cn_normal_constraint_max_abs': float(np.max(np.abs(dnormal @ u_next))),
        'cn_energy_identity_residual': float(energy_residual),
        'cn_mass_change': float(np.ones(nr * nt) @ mass @ (u_next - u)),
        'arbitrary_state_energy_ratio': float((v_next @ mass @ v_next) / (v @ mass @ v)),
        'minimum_stiffness_generalized_eigenvalue': float(lambdas[0]),
        'second_stiffness_generalized_eigenvalue': float(lambdas[1]),
        'euclidean_unweighted_diffusion_multiplier_delta_0_2': float(np.log(1.2 / .8) / .4),
    }
    convergence = []
    for n in [24, 48, 96, 192]:
        _, m, _, k = periodic_complex(n)
        theta = np.arange(n) * 2 * np.pi / n
        c = np.cos(theta) + .25 * np.sin(2 * theta)
        final = .4
        steps = int(np.ceil(final / (.2 * 2 * np.pi / n)))
        dt = final / steps
        update = np.linalg.solve(m + epsilon * dt / 2 * k, m - epsilon * dt / 2 * k)
        for _ in range(steps):
            c = update @ c
        err = l2_error(c, final, epsilon)
        entry = {'n': n, 'steps': steps, 'dt': dt, 'l2_error': err}
        if convergence:
            entry['observed_order'] = float(np.log2(convergence[-1]['l2_error'] / err))
        convergence.append(entry)
    assert structure['d1_d0_max_abs'] == 0
    assert structure['normal_extension_max_abs'] == 0
    assert structure['generator_intertwining_max_abs'] < 1e-10
    assert structure['constraint_intertwining_max_abs'] < 1e-10
    assert structure['cn_full_vs_reduced_max_abs'] < 1e-10
    assert structure['cn_normal_constraint_max_abs'] < 1e-10
    assert abs(structure['cn_energy_identity_residual']) < 1e-10
    assert abs(structure['cn_mass_change']) < 1e-10
    assert structure['arbitrary_state_energy_ratio'] <= 1 + 1e-12
    report = {
        'scope': 'circle, exact geometry, angular/radial product FEEC; not Cartesian-grid implementation',
        'structure': structure, 'convergence': convergence,
    }
    path = Path(__file__).with_name('verification.json')
    path.write_text(json.dumps(report, indent=2), encoding='utf-8')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
