"""Audit the current GMRE candidate, not the old double-relaxation model.

The matrix experiment checks Galerkin algebra only. The sphere experiment is
an exact spatially uniform reduction with full-space demagnetization N=1/3.
No full PDE, timing, convergence, or unconditional stability claim is made.
"""
import json
import math
from pathlib import Path

import numpy as np


def langevin(x):
    if abs(x) < 0.01:
        return x / 3 - x**3 / 45 + 2 * x**5 / 945 - x**7 / 4725
    return 1 / math.tanh(x) - 1 / x


def inverse_langevin(s, ms=1.0, chi=1.0):
    if s == 0:
        return 0.0
    if not 0 < s < ms:
        raise ValueError("outside material saturation interval")
    alpha = 3 * chi / ms
    lo, hi = 0.0, max(2.0, 2.0 / (1 - s / ms))
    for _ in range(75):
        mid = (lo + hi) / 2
        if langevin(mid) < s / ms:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / (2 * alpha)


def q_value(s):
    return 1.0 if s == 0 else s / inverse_langevin(s)


def psi(s, kappa=1 / 3):
    if s == 0:
        return 0.0
    ell = inverse_langevin(s)
    x = 3 * ell
    if x < 0.01:
        logratio = x*x / 6 - x**4 / 180 + x**6 / 2835
    else:
        logratio = x - math.log(2) + math.log1p(-math.exp(-2*x)) - math.log(x)
    return s * ell - logratio / 3 - kappa * s*s / 2


def theta(phi):
    v = min(1.0, max(0.0, phi))
    return v*v * (3 - 2*v)


rng = np.random.default_rng(20261024)
factor_errors, source_errors, coeff_bounds = [], [], []
for ms, chi, tau, kappa in [(1, 1, 1, 1/3), (1.8, .4, .2, .5), (.7, 2.5, .8, .2)]:
    for _ in range(300):
        theta_value = 10 ** rng.uniform(-12, 0)
        x = 10 ** rng.uniform(-4, 7)
        s = ms * langevin(x)
        ell = x / (3 * chi / ms)
        q = s / ell
        e = rng.normal(size=3)
        e /= np.linalg.norm(e)
        m = theta_value * s * e
        h = rng.normal(size=3) * 10 ** rng.uniform(-1, 3)
        a, b = q / tau, (3 * chi - q) / (2 * tau)
        kmat = theta_value * (a * np.outer(e, e) + b * (np.eye(3) - np.outer(e, e)))
        he = (ell - kappa * s) * e
        rate = (1 - kappa * q) / tau
        # Compute K*He by its parallel eigenvector to avoid artificial
        # roundoff from a dense matrix acting on a huge parallel field.
        khe = theta_value * a * (ell - kappa * s) * e
        factor_errors.append(float(np.linalg.norm(khe - rate * m) / (1 + np.linalg.norm(rate * m))))
        r_original = -khe + kmat @ h
        r_factored = -rate * m + kmat @ h
        source_errors.append(float(np.linalg.norm(r_original - r_factored) / (1 + np.linalg.norm(r_original))))
        assert (1 - kappa * chi) / tau - 1e-12 <= rate <= 1 / tau + 1e-12
        assert np.linalg.eigvalsh(kmat).min() >= -1e-12
    coeff_bounds.append({"Ms": ms, "chi_L": chi, "tau_r": tau, "kappa": kappa,
                         "rate_lower": (1-kappa*chi)/tau, "rate_upper": 1/tau})


# An abstract conforming-gradient Galerkin model. G has orthonormal columns;
# it is not a mesh or a production approximation to the exterior domain.
ncell, npotential = 12, 9
gmat, _ = np.linalg.qr(rng.normal(size=(3*ncell, npotential)))
kmatrix = np.zeros((3*ncell, 3*ncell))
rates, old = [], []
for j in range(ncell):
    th = 10 ** rng.uniform(-8, 0)
    s = rng.uniform(.01, .95)
    e = rng.normal(size=3)
    e /= np.linalg.norm(e)
    q = q_value(s)
    rates.extend([(1-q/3)] * 3)
    old.extend(th * s * e)
    aa, bb = q, (3-q)/2
    kmatrix[3*j:3*j+3, 3*j:3*j+3] = th * (aa*np.outer(e,e) + bb*(np.eye(3)-np.outer(e,e)))
rates, old = np.array(rates), np.array(old)
ha, transport = rng.normal(size=3*ncell), rng.normal(size=3*ncell)
elimination_results = []
for dt in [.001, .1, 1.0, 100.0]:
    alpha = 1/dt + rates
    omega = 1/alpha
    rhs_m = old/dt - transport
    field_matrix = gmat.T @ gmat + gmat.T @ (omega[:,None] * kmatrix) @ gmat
    field_rhs = -gmat.T @ (omega * (rhs_m + kmatrix @ ha))
    phi = np.linalg.solve(field_matrix, field_rhs)
    new_m = omega * (rhs_m + kmatrix @ (ha + gmat @ phi))
    coupled_matrix = np.block([[np.diag(alpha), -kmatrix @ gmat],
                               [gmat.T, gmat.T @ gmat]])
    coupled_rhs = np.concatenate([rhs_m + kmatrix @ ha, np.zeros(npotential)])
    direct = np.linalg.solve(coupled_matrix, coupled_rhs)
    elimination_results.append({
        "dt": dt,
        "relative_difference_to_coupled_solve": float(np.linalg.norm(np.concatenate([new_m,phi])-direct)/(1+np.linalg.norm(direct))),
        "magnetic_constraint_residual": float(np.linalg.norm(gmat.T @ (new_m + gmat @ phi))),
        "min_field_eigenvalue": float(np.linalg.eigvalsh(field_matrix).min()),
        "max_field_eigenvalue": float(np.linalg.eigvalsh(field_matrix).max()),
        "proven_spectral_upper_bound": 1 + 1.5/(1-1/3),
    })


# A sphere, uniform aligned m and h_a, Phi=1, u=0. N=kappa=1/3.
# For these chosen parameters the exact original reaction is m'=q(m)*Ha-m.
ha_sphere, n_demag, kappa_sphere, m0 = 10.0, 1/3, 1/3, .2
q0 = q_value(m0)
rate0 = 1-kappa_sphere*q0
equilibrium = langevin(3*ha_sphere)


def sphere_energy(m):
    if not 0 <= m < 1:
        return None
    return psi(m) + n_demag*m*m/2 - ha_sphere*m


def monotone_root(fun, lo, hi):
    assert fun(lo) <= 0 <= fun(hi)
    for _ in range(90):
        mid = (lo+hi)/2
        if fun(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo+hi)/2


sphere_rows = []
for dt in [.02, .05, .1, .5, 2.0, 100.0]:
    frozen_m = (m0/dt + q0*ha_sphere)/(1/dt + rate0 + q0*n_demag)
    # Positive control: old mobility, new true nonlinear energy derivative.
    implicit_m = monotone_root(lambda m: m-m0 + dt*q0*(inverse_langevin(m)-ha_sphere), m0, equilibrium)
    sphere_rows.append({"dt": dt, "frozen_rate_and_mobility_m": frozen_m,
                        "frozen_admissible": bool(0 <= frozen_m < 1),
                        "frozen_energy": sphere_energy(frozen_m),
                        "implicit_true_force_m": implicit_m,
                        "implicit_true_force_energy": sphere_energy(implicit_m)})


def langevin_derivative(x):
    if abs(x) < .01:
        return 1/3-x*x/15+2*x**4/189-x**6/675
    return 1/(x*x) - (0.0 if x > 350 else 1/math.sinh(x)**2)


def centered_rate(s, applied):
    seq = langevin(3*applied)
    if abs(s-seq) < 1e-7:
        ell_eq = inverse_langevin(seq)
        dell_eq = 1/(3*langevin_derivative(3*ell_eq))
        dq_eq = 1/ell_eq-seq*dell_eq/(ell_eq*ell_eq)
        return 1-applied*dq_eq
    return (s-applied*q_value(s))/(s-seq)


def exponential_midpoint_step(s, dt, applied):
    seq = langevin(3*applied)
    rate = centered_rate(s, applied)
    predictor = seq + math.exp(-dt*rate/2)*(s-seq)
    midpoint_rate = centered_rate(predictor, applied)
    return seq + math.exp(-dt*midpoint_rate)*(s-seq)


def scalar_rk4(s, final_time, nstep, applied):
    dt = final_time/nstep
    def f(v):
        return q_value(v)*applied-v
    for _ in range(nstep):
        k1 = f(s)
        k2 = f(s+dt*k1/2)
        k3 = f(s+dt*k2/2)
        k4 = f(s+dt*k3)
        s += dt*(k1+2*k2+2*k3+k4)/6
    return s


positive_steps = []
for dt in [.02, .05, .1, .5, 2.0, 100.0]:
    new_s = exponential_midpoint_step(m0, dt, ha_sphere)
    positive_steps.append({"dt":dt, "m":new_s, "energy":sphere_energy(new_s),
                           "within_initial_equilibrium_interval": bool(m0 <= new_s <= equilibrium)})

order_applied, order_time = 1.2, .7
ref_coarse = scalar_rk4(m0, order_time, 4096, order_applied)
ref_fine = scalar_rk4(m0, order_time, 8192, order_applied)
order_rows = []
last_error = None
for nstep in [10,20,40,80,160]:
    s = m0
    for _ in range(nstep):
        s = exponential_midpoint_step(s, order_time/nstep, order_applied)
    error = abs(s-ref_fine)
    order_rows.append({"steps":nstep,"dt":order_time/nstep,"absolute_error":error,
                       "observed_order":None if last_error is None else math.log(last_error/error,2)})
    last_error = error


phi_a, phi_b = .1, .3
ma, mb = .99*theta(phi_a), .99*theta(phi_b)
midphi, midm = (phi_a+phi_b)/2, (ma+mb)/2
geometry = {"endpoint_a": {"Phi":phi_a,"m":ma,"theta":theta(phi_a)},
            "endpoint_b": {"Phi":phi_b,"m":mb,"theta":theta(phi_b)},
            "straight_midpoint": {"Phi":midphi,"m":midm,"theta":theta(midphi),
                                  "admissible": bool(midm < theta(midphi))}}

result = {"scope": "constitutive identities; abstract Galerkin elimination; exact uniform-sphere counterexample; no full PDE scheme",
          "factorization": {"states":len(factor_errors), "max_scaled_error":max(factor_errors),
                            "max_scaled_source_error":max(source_errors), "rate_bounds":coeff_bounds},
          "galerkin_elimination": elimination_results,
          "sphere": {"Ms":1.0,"chi_L":1.0,"tau_r":1.0,"kappa":kappa_sphere,
                     "demagnetizing_factor":n_demag,"Ha":ha_sphere,"m0":m0,
                     "q0":q0,"equilibrium":equilibrium,"initial_energy":sphere_energy(m0),
                     "frozen_saturation_threshold_dt":(1-m0)/(q0*ha_sphere-1),"steps":sphere_rows},
          "scalar_equilibrium_centered_exponential_midpoint":{
              "scope":"exact uniform-sphere scalar reduction only, constant field, N=kappa=1/3",
              "large_step_checks":positive_steps,
              "order_test":{"applied_field":order_applied,"T":order_time,
                            "rk4_reference_difference":abs(ref_coarse-ref_fine),"results":order_rows}},
          "nonconvex_admissible_domain":geometry}
assert max(factor_errors) < 1e-12
assert max(source_errors) < 1e-12
assert all(row["relative_difference_to_coupled_solve"] < 1e-11 for row in elimination_results)
assert all(row["magnetic_constraint_residual"] < 1e-11 for row in elimination_results)
assert any(not row["frozen_admissible"] for row in sphere_rows)
assert all(row["implicit_true_force_energy"] <= sphere_energy(m0)+1e-12 for row in sphere_rows)
assert not geometry["straight_midpoint"]["admissible"]
assert all(row["within_initial_equilibrium_interval"] for row in positive_steps)
assert all(row["energy"] <= sphere_energy(m0)+1e-12 for row in positive_steps)
assert abs(ref_coarse-ref_fine) < 1e-10
assert order_rows[-1]["observed_order"] > 1.9
dest = Path(__file__).with_name("magnetic-local-elimination-audit.json")
dest.write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding="utf-8")
print(json.dumps(result,ensure_ascii=False,indent=2))
