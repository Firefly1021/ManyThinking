"""Constitutive benchmark only: prescribed local Maxwell field, no fluid PDE.

GMRE with a low-order Weiss equilibrium curve versus a constant-time Debye
reference with the same full equilibrium curve and the same weak-field time.
The synchronized rotating solution is computed from scalar balance equations.
"""
import csv
import json
import math
from pathlib import Path

BASE = Path(__file__).resolve().parent
MS = 1.0
CHI_L = 1.0
TAU_R = 1.0
KAPPA = 1.0 / 3.0
CHI_0 = CHI_L / (1.0 - KAPPA * CHI_L)
TAU_0 = TAU_R * CHI_0 / CHI_L


def langevin(x):
    if abs(x) < 0.01:
        return x / 3 - x**3 / 45 + 2 * x**5 / 945 - x**7 / 4725
    return 1.0 / math.tanh(x) - 1.0 / x


def bisect_increasing(fn, target, lo, hi):
    for _ in range(85):
        mid = (lo + hi) / 2
        if fn(mid) < target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def ell(r):
    if r == 0:
        return 0.0
    target = r / MS
    hi = max(2.0, 2.0 / (1.0 - target))
    x = bisect_increasing(langevin, target, 0.0, hi)
    return x * MS / (3.0 * CHI_L)


def g(r):
    return ell(r) - KAPPA * r


def coefficients(r):
    q = CHI_L if r == 0 else r / ell(r)
    return q / TAU_R, (3 * CHI_L - q) / (2 * TAU_R)


def response(amplitude, omega):
    eq = bisect_increasing(g, amplitude, 0.0, MS * (1 - 1e-12))

    def required_h2(r):
        _, b = coefficients(r)
        return g(r) ** 2 + (omega * r / b) ** 2

    r = bisect_increasing(required_h2, amplitude**2, 0.0, eq)
    a, b = coefficients(r)
    lag = math.atan2(omega * r / b, g(r))
    # At t=0, h=(H,0), m=r(cos(lag),-sin(lag)).
    e = (math.cos(lag), -math.sin(lag))
    tangent = (-e[1], e[0])
    h_dot_e = amplitude * e[0]
    rhs = [a * (h_dot_e - g(r)) * e[i]
           + b * (amplitude * (i == 0) - h_dot_e * e[i])
           for i in range(2)]
    residual = math.hypot(*(rhs[i] - omega * r * tangent[i]
                            for i in range(2)))
    return {
        'H': amplitude, 'omega': omega,
        'equilibrium_magnitude': eq,
        'gmre_magnitude': r, 'gmre_lag_degrees': math.degrees(lag),
        'debye_magnitude': eq / math.sqrt(1 + (omega * TAU_0)**2),
        'debye_lag_degrees': math.degrees(math.atan(omega * TAU_0)),
        'rotating_balance_residual': residual,
    }


rows = [response(h, omega) for omega in [0.2, 1.0, 5.0]
        for h in [0.001, 0.05, 1.0, 3.0]]
with (BASE / 'magnetization-rotating-response.csv').open(
        'w', newline='', encoding='utf-8-sig') as handle:
    writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)
summary = {
    'scope': 'constitutive synchronized balance; not PDE or stability proof',
    'parameters': {'Ms': MS, 'chi_L': CHI_L, 'tau_r': TAU_R,
                   'kappa': KAPPA, 'chi_0': CHI_0, 'tau_0': TAU_0,
                   'beta': 0.0},
    'max_balance_residual': max(row['rotating_balance_residual'] for row in rows),
    'omega_1': [row for row in rows if row['omega'] == 1.0],
}
(BASE / 'magnetization-rotating-response.json').write_text(
    json.dumps(summary, ensure_ascii=False, indent=2), encoding='utf-8')
print(json.dumps(summary, ensure_ascii=False, indent=2))
