"""Independent point-jet checks of continuous identities, not a PDE solver."""
from pathlib import Path
import json
import numpy as np

ROOT = Path(__file__).resolve().parent
rng = np.random.default_rng(20261023)

def sym(a):
    return (a + a.T) / 2

def stress(g, m, h, le, mu):
    return -le * np.outer(g, g) + mu * sym(np.outer(m + h, h))

def linear_stress(g, m, h, gs, ms, hs, le, mu):
    return (-le * (np.outer(gs, g) + np.outer(g, gs) - np.outer(gs, gs))
            + mu * sym(np.outer(ms + hs, h)
                       + np.outer(m + h - ms - hs, hs)))

def point_check(constrained):
    phi = rng.normal()
    g, m, h = rng.normal(size=(3, 3))
    phi_hess = sym(rng.normal(size=(3, 3)))
    grad_lapl_phi = rng.normal(size=3)
    gh = sym(rng.normal(size=(3, 3)))  # curl h = 0
    gm = rng.normal(size=(3, 3))
    if constrained:
        gm[2, 2] -= np.trace(gm + gh)  # div(m+h)=0
    lam, eps, mu = np.exp(rng.normal(size=3))
    le = lam * eps
    f = 2 * phi - 6 * phi**2 + 4 * phi**3
    fp = 2 - 12 * phi + 12 * phi**2
    w = lam * (-eps * np.trace(phi_hess) + f / eps)
    gw = lam * (-eps * grad_lapl_phi + fp * g / eps)
    ge = le * phi_hess @ g + lam / eps * f * g
    # Differentiate the cross product directly, not the proposed stress identity.
    dc = np.column_stack([np.cross(gm[:, j], h) + np.cross(m, gh[:, j])
                          for j in range(3)])
    curl_cross = np.array([dc[2, 1]-dc[1, 2], dc[0, 2]-dc[2, 0],
                           dc[1, 0]-dc[0, 1]])
    original_force = -phi * gw + mu * (gh @ m + curl_cross / 2)
    div_sigma = np.zeros(3)
    for j in range(3):
        dg, dm, dh = phi_hess[:, j], gm[:, j], gh[:, j]
        derivative = (-le * (np.outer(dg, g) + np.outer(g, dg))
                      + mu * sym(np.outer(dm + dh, h)
                                 + np.outer(m + h, dh)))
        div_sigma += derivative[:, j]
    pressure_shift_gradient = g * w + phi * gw - ge + mu * gh.T @ h
    predicted = div_sigma - pressure_shift_gradient
    exact_defect = mu * h * np.trace(gm + gh)
    scale = max(1., np.linalg.norm(original_force), np.linalg.norm(predicted))
    return (np.linalg.norm(predicted-original_force-exact_defect)/scale,
            np.linalg.norm(predicted-original_force)/scale,
            np.linalg.norm(exact_defect)/scale)

out = {}
for constrained in (True, False):
    residuals = np.array([point_check(constrained) for _ in range(1000)])
    out['constrained' if constrained else 'unconstrained'] = dict(
        samples=1000, max_scaled_identity_residual=float(residuals[:, 0].max()),
        max_scaled_force_difference=float(residuals[:, 1].max()),
        max_scaled_expected_constraint_defect=float(residuals[:, 2].max()))
    assert residuals[:, 0].max() < 2e-12

errors = []
for _ in range(1000):
    g, m, h, gs, ms, hs = rng.normal(size=(6, 3))
    le, mu = np.exp(rng.normal(size=2))
    remainder = (-le * np.outer(g-gs, g-gs)
                 + mu * sym(np.outer(m-ms+h-hs, h-hs)))
    lhs = stress(g, m, h, le, mu)-linear_stress(g, m, h, gs, ms, hs, le, mu)
    errors.append(np.linalg.norm(lhs-remainder)/max(1., np.linalg.norm(lhs)))
out['affine_polarization'] = dict(samples=1000,
    max_scaled_remainder_residual=float(max(errors)))
assert max(errors) < 2e-12

g, m, h, eg, em, eh = rng.normal(size=(6, 3))
le, mu = 1.3, .7
scales = []
for tau in (.4, .2, .1, .05):
    lin = linear_stress(g, m, h, g-tau*tau*eg, m-tau*tau*em,
                        h-tau*tau*eh, le, mu)
    scales.append(dict(tau=tau, stress_error=float(np.linalg.norm(stress(g,m,h,le,mu)-lin))))
ratios = [np.log2(scales[i]['stress_error']/scales[i+1]['stress_error'])
          for i in range(len(scales)-1)]
out['quadratic_predictor_defect'] = dict(samples=scales, observed_powers=ratios,
    meaning='O(tau^4) stress polarization remainder only; not scheme time order')
assert max(abs(x-4.) for x in ratios) < 1e-8

out['scope'] = ('Pointwise continuous algebra and affine stress remainder. '
                'No discrete energy theorem, decoupled solve, FEM equivalence, '
                'PDE convergence, or performance is established.')
(ROOT/'total-stress-checks.json').write_text(json.dumps(out, indent=2), encoding='utf-8')
print(json.dumps(out, indent=2))
