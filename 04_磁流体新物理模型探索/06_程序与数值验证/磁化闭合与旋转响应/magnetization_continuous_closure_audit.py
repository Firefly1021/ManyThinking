"""Directional-derivative and pure-phase checks for the continuous candidate.

This checks constitutive formulas only, not PDE solvability or invariance.
"""
import json
import math
from pathlib import Path

MS, CHI_L, TAU, KAPPA = 1.0, 1.0, 1.0, 1.0 / 3.0
ALPHA = 3.0 * CHI_L / MS


def langevin(x):
    if abs(x) < 0.01:
        return x / 3 - x**3 / 45 + 2 * x**5 / 945 - x**7 / 4725
    return 1 / math.tanh(x) - 1 / x


def ell(s):
    if s == 0:
        return 0.0
    lo, hi = 0.0, max(2.0, 2.0 / (1 - s / MS))
    for _ in range(90):
        mid = (lo + hi) / 2
        if langevin(mid) < s / MS:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / (2 * ALPHA)


def psi(s):
    if s == 0:
        return 0.0
    field = ell(s)
    x = ALPHA * field
    if x < 0.01:
        logratio = x*x/6 - x**4/180 + x**6/2835
    else:
        logsinh = x - math.log(2) + math.log1p(-math.exp(-2*x))
        logratio = logsinh - math.log(x)
    return s * field - MS / ALPHA * logratio - KAPPA*s*s/2


def theta(phi):
    x = max(0.0, min(1.0, phi))
    return x*x*(3-2*x)


def dtheta(phi):
    return 6*phi*(1-phi) if 0 < phi < 1 else 0.0


def norm(v):
    return math.sqrt(sum(x*x for x in v))


def potential(phi, m):
    t = theta(phi)
    return t * psi(norm(m)/t)


errs = []
for phi in [0.2, 0.5, 0.8]:
    t = theta(phi)
    for s in [0.05, 0.5, 0.95]:
        e = [2/math.sqrt(14), -1/math.sqrt(14), 3/math.sqrt(14)]
        m = [t*s*x for x in e]
        g = ell(s)-KAPPA*s
        dphi = 1e-6
        observed = (potential(phi+dphi, m)-potential(phi-dphi, m))/(2*dphi)
        expected = dtheta(phi)*(psi(s)-s*g)
        errs.append(abs(observed-expected)/(1+abs(expected)))
        for j in range(3):
            step = 1e-6*t
            plus, minus = m.copy(), m.copy()
            plus[j] += step
            minus[j] -= step
            observed = (potential(phi, plus)-potential(phi, minus))/(2*step)
            expected = g*e[j]
            errs.append(abs(observed-expected)/(1+abs(expected)))

endpoint = []
for t in [1e-2, 1e-6, 1e-12]:
    s = 0.99*MS
    e, h = [1.0, 0.0, 0.0], [0.2, 0.7, -0.1]
    q = s/ell(s)
    a, b = q/TAU, (3*CHI_L-q)/(2*TAU)
    g = ell(s)-KAPPA*s
    source = [-t*(a*(g-h[0])*e[j]-b*(h[j]-h[0]*e[j])) for j in range(3)]
    bound = t*(MS+1.5*CHI_L*norm(h))/TAU
    endpoint.append({'theta':t,'source_norm':norm(source),'uniform_bound':bound})

result = {
    'scope':'constitutive derivatives and source bound only; no PDE theorem',
    'parameters':{'Ms':MS,'chi_L':CHI_L,'tau_r':TAU,'kappa':KAPPA},
    'directional_checks':len(errs),
    'max_scaled_directional_error':max(errs),
    'nonmagnetic_endpoint_checks':endpoint,
}
assert max(errs) < 1e-6
assert all(row['source_norm'] <= row['uniform_bound'] for row in endpoint)
dest=Path(__file__).with_name('magnetization-continuous-closure-audit.json')
dest.write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
