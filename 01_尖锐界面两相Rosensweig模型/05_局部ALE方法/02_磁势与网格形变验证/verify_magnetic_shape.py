"""Small fitted P1 FEM checks; these are operator checks, not a PDE solver."""
from pathlib import Path
import json
import numpy as np

OUT = Path(__file__).resolve().parent
rng = np.random.default_rng(1102)
n = 5
X = np.array([(i / (n - 1), j / (n - 1)) for j in range(n) for i in range(n)])
tri = []
for j in range(n - 1):
    for i in range(n - 1):
        p = j * n + i
        tri.extend([(p, p + 1, p + n + 1), (p, p + n + 1, p + n)])
tri = np.array(tri)
phase = np.array([int(X[t, 0].mean() > .5) for t in tri])
keys = sorted({(int(s), int(i)) for t, s in zip(tri, phase) for i in t})
lookup = {k: i for i, k in enumerate(keys)}
mdofs = np.array([[lookup[(int(s), int(i))] for i in t] for t, s in zip(tri, phase)])
nm = len(keys)
Mv = np.array([[.3 + x + .4*y + .7*s, -.2 + .6*x - y - .2*s]
               for s, i in keys for x, y in [X[i]]])
M = Mv.ravel()
ha = np.array([.4, -.15])
qpts = np.array([[2/3, 1/6, 1/6], [1/6, 2/3, 1/6], [1/6, 1/6, 2/3]])

def assemble(x, velocity=None):
    K = np.zeros((len(x), len(x)))
    B = np.zeros((len(x), 2*nm))
    W = np.zeros((2*nm, 2*nm))
    f = np.zeros(len(x))
    dK, dB, dW, df = K.copy(), B.copy(), W.copy(), f.copy()
    elements = []
    for t, mi in zip(tri, mdofs):
        pts = x[t]
        det = np.linalg.det(np.column_stack((pts[1]-pts[0], pts[2]-pts[0])))
        assert det > 0
        area = det / 2
        grad = np.linalg.inv(np.column_stack((np.ones(3), pts)))[1:, :].T
        Kg = area * grad @ grad.T
        Bg = np.zeros((3, 6))
        for j in range(3):
            Bg[:, 2*j:2*j+2] = area/3 * grad
        Wg = np.kron(area/12 * (np.ones((3, 3)) + np.eye(3)), np.eye(2))
        ids = np.array([[2*j, 2*j+1] for j in mi]).ravel()
        K[np.ix_(t,t)] += Kg
        B[np.ix_(t,ids)] += Bg
        W[np.ix_(ids,ids)] += Wg
        f[t] += area * grad @ ha
        if velocity is not None:
            Da = velocity[t].T @ grad  # Da_ij = partial_j a_i
            div = np.trace(Da)
            dg = -grad @ Da
            dK[np.ix_(t,t)] += area*(div*grad@grad.T + dg@grad.T + grad@dg.T)
            db = np.zeros((3,6))
            for j in range(3):
                db[:, 2*j:2*j+2] = area/3 * (div*grad + dg)
            dB[np.ix_(t,ids)] += db
            dW[np.ix_(ids,ids)] += div*Wg
            df[t] += area*(div*grad+dg)@ha
        elements.append((t, ids, area, grad))
    return K,B,W,f,dK,dB,dW,df,elements

def potential(K,B,f,m):
    phi = np.zeros(len(K))
    # Fixed-node gauge avoids a geometry-dependent mean-zero coefficient basis.
    phi[1:] = np.linalg.solve(K[1:,1:], (f-B@m)[1:])
    return phi

def energies(x,m):
    K,B,W,f,*_ = assemble(x)
    p = potential(K,B,f,m)
    return .5*p@K@p, .5*m@W@m + .5*p@K@p

# Nontrivial moving interface and interior motion; outer nodes fixed.
a = rng.normal(size=X.shape)*.08
boundary = np.any((X == 0) | (X == 1), axis=1)
a[boundary] = 0
K,B,W,f,dK,dB,dW,df,elems = assemble(X,a)
phi = potential(K,B,f,M)
G = .5*phi@dK@phi + phi@dB@M - phi@df
mdot = rng.normal(size=M.shape)*.1
pred = -phi@B@mdot - G
shape_errors = []
for eps in [1e-3, 1e-4, 1e-5]:
    fd = (energies(X+eps*a,M+eps*mdot)[0] - energies(X-eps*a,M-eps*mdot)[0])/(2*eps)
    shape_errors.append({'epsilon':eps, 'absolute_error':float(abs(fd-pred))})

# Verify the projected test and full magnetic-energy exchange for b_1.
H = np.linalg.solve(W, B.T@phi)
u = rng.normal(size=X.shape)*.2
u[boundary] = 0
C = np.zeros_like(W)
for t, ids, area, grad in elems:
    rnod = u[t]-a[t]
    diva = np.trace(a[t].T@grad)
    loc = np.zeros((3,3))
    for lam in qpts:
        r = lam@rnod
        rgrad = grad@r
        loc += area/3 * (.5*np.outer(lam,rgrad)-.5*np.outer(rgrad,lam)+.5*diva*np.outer(lam,lam))
    C[np.ix_(ids,ids)] += np.kron(loc,np.eye(2))
mdot_adv = -np.linalg.solve(W, C@M)
force_power = H@C@M - G
total_rate = M@W@mdot_adv + .5*M@dW@M - phi@B@mdot_adv-G
eps = 1e-5
fd_total = (energies(X+eps*a,M+eps*mdot_adv)[1]-energies(X-eps*a,M-eps*mdot_adv)[1])/(2*eps)

# A pure interior mesh motion has zero physical-interface work, but the naive
# continuous divergence identity does not follow from the discrete constraint.
ai = np.zeros_like(X)
ai[2*n+1] = [.17,-.11]  # x=.25,y=.5; support does not move x=.5 interface nodes
ki,bi,wi,fi,dki,dbi,dwi,dfi,ee = assemble(X,ai)
pi = potential(ki,bi,fi,M)
Gi = .5*pi@dki@pi + pi@dbi@M-pi@dfi
advection = 0.
for t,ids,area,grad in ee:
    h = pi[t]@grad
    Dm = M[ids].reshape(3,2).T@grad
    advection += area*(Dm@ai[t].mean(axis=0))@h
naive_residual = advection + Gi

res = {
 'mesh': {'nodes':len(X),'triangles':len(tri),'magnetization_scalar_nodes':nm},
 'static_constraint_residual':float(np.linalg.norm(K@phi+B@M-f)),
 'shape_chain_rule':shape_errors,
 'projection_residual':float(np.linalg.norm(W@H-B.T@phi)),
 'skew_transport_metric_residual':float(np.linalg.norm(C+C.T-dW)),
 'total_magnetic_exchange_residual':float(abs(total_rate-force_power)),
 'total_exchange_centered_difference_error':float(abs(fd_total-force_power)),
 'naive_A_minus_interface_work_for_interior_motion':float(naive_residual),
 'scope':'P1 fitted FE operator verification only; no full PDE time stepping, no BDF2 stability theorem.'
}
assert res['static_constraint_residual'] < 1e-12
assert shape_errors[-1]['absolute_error'] < 1e-8
assert res['projection_residual'] < 1e-12
assert res['skew_transport_metric_residual'] < 1e-12
assert res['total_magnetic_exchange_residual'] < 1e-12
assert res['total_exchange_centered_difference_error'] < 1e-8
assert abs(naive_residual) > 1e-6
(OUT/'verification.json').write_text(json.dumps(res,indent=2),encoding='utf-8')
print(json.dumps(res,indent=2))
