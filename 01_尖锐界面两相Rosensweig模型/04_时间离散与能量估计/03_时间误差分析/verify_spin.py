"""Closed triangular inclusion. Run with Python 3 and NumPy.

The zero magnetic fields, constant curvature, constant SAV and moving
surface equations are eliminated analytically as in the accompanying note.
Pressure absorbs the constant capillary jump. All remaining bulk unknowns
are obtained by mixed finite element solves, with no manufactured loads.
"""
from pathlib import Path
import csv
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

T, NU, THETA, V0 = 0.2, 0.05, 0.8, 0.05
angles = 2 * np.pi * np.arange(3) / 3
inner = np.stack([np.cos(angles), np.sin(angles)], axis=-1)
ref = np.vstack([inner, 2 * inner])
tri = [(0, 1, 2)]
for i in range(3):
    j = (i + 1) % 3
    tri.extend([(i, i + 3, j + 3), (i, j + 3, j)])
tri = np.array(tri)
pairs = [(0, 1), (1, 2), (2, 0)]
edges = sorted({tuple(sorted((cell[i], cell[j]))) for cell in tri for i, j in pairs})
nodes = []
for k, cell in enumerate(tri):
    edge_ids = [6 + edges.index(tuple(sorted((cell[i], cell[j])))) for i, j in pairs]
    nodes.append([*cell, *edge_ids, 6 + len(edges) + k])
# At each exterior corner u=0. Each exterior midpoint has only a tangent DOF.
cols = []
for i in range(max(map(max, nodes)) + 1):
    if 3 <= i < 6:
        continue
    if 6 <= i < 6 + len(edges) and min(edges[i - 6]) >= 3:
        a, b = edges[i - 6]
        tangent = ref[b] - ref[a]
        cols.append((i, tangent / np.linalg.norm(tangent)))
    else:
        cols.extend([(i, np.eye(2)[0]), (i, np.eye(2)[1])])
nv = len(cols)
local = np.zeros((len(tri), 7, 2, nv))
for c, (node, direction) in enumerate(cols):
    for k, cell in enumerate(nodes):
        if node in cell:
            local[k, cell.index(node), :, c] = direction

# A 5 by 5 Duffy product rule, normalized by the triangle area.
r, weights = np.polynomial.legendre.leggauss(5)
r, weights = (1 + r) / 2, weights / 2
lam = np.array([[1-x, x*(1-y), x*y] for x in r for y in r])
qw = np.array([2*x*wx*wy for x, wx in zip(r, weights) for wy in weights])
shape = np.column_stack([lam*(2*lam-1),
                         *[4*lam[:, i]*lam[:, j] for i, j in pairs],
                         27*np.prod(lam, axis=1)])
dlam = np.zeros((len(qw), 7, 3))
for i in range(3):
    dlam[:, i, i] = 4*lam[:, i]-1
    dlam[:, 6, i] = 27*lam[:, (i+1) % 3]*lam[:, (i+2) % 3]
for a, (i, j) in enumerate(pairs):
    dlam[:, 3+a, i], dlam[:, 3+a, j] = 4*lam[:, j], 4*lam[:, i]
basis = np.einsum("ql,klci->kqci", shape, local)
grad_ref = np.einsum("qla,klci->kqaci", dlam, local)
mass_unit = np.einsum("kqci,kqcj,q->kij", basis, basis, qw)
mean = np.einsum("qci,q->ci", basis[0], qw)
spin_mass = lam.T @ (qw[:, None]*lam)
ones = np.ones(3)


def geometry(shift):
    x = ref.copy()
    x[:3] += shift
    corners = x[tri]
    affine = np.concatenate([np.ones((len(tri), 3, 1)), corners], axis=2)
    area = np.linalg.det(affine)/2
    assert np.all(area > 0)
    grad = np.linalg.inv(affine)[:, 1:, :].transpose(0, 2, 1)
    return x, area, grad


def mixed_matrices(area, grad, adv=None):
    # Gradient axes are the physical derivative and the vector component.
    g = np.einsum("kqaci,kad->kqdci", grad_ref, grad)
    sym = 0.5 * (g + g.swapaxes(2, 3))
    w = area[:, None] * qw[None, :]
    stiff = 2*NU*np.einsum("kqdci,kqdcj,kq->ij", sym, sym, w, optimize=True)
    div = np.einsum("kqddi,qa,kq->kai", g, lam, w, optimize=True).reshape(-1, nv)
    # Pressure quotient by constants. The last row follows by zero wall flux.
    if adv is not None:
        transport = np.einsum("kqdci,kqd->kqci", g, adv)
        c = np.einsum("kqci,kqcj,kq->ij", basis, transport, w, optimize=True)
        stiff += 0.5*(c-c.T)
    return stiff, div


def mix_solve(a, div, rhs):
    b = div[:-1]
    matrix = np.block([[a, -b.T], [b, np.zeros((len(b), len(b)))]])
    sol = np.linalg.solve(matrix, np.r_[rhs, np.zeros(len(b))])
    u = sol[:nv]
    assert np.max(np.abs(div @ u)) < 2e-11
    return u


def mass(area):
    return np.einsum("k,kij->ij", area, mass_unit)


x0, areas0, grad0 = geometry(np.zeros(2))
graph_radius = THETA / (2*np.sqrt(2)) / np.linalg.norm(grad0, axis=-1).max()
stiff0, div0 = mixed_matrices(areas0, grad0)
assert np.linalg.matrix_rank(div0[:-1]) == len(div0)-1
z = mix_solve(mass(areas0), div0, mean[0])
u0 = z * (V0 / (mean[0] @ z))


def run(nsteps, corrected):
    dt = T/nsteps
    shifts, velocities, spin = [np.zeros(2)], [u0], [ones]
    areas, vertices = [areas0], [x0]
    peak_error, shift_max, mismatch = 0., 0., 0.
    for n in range(1, nsteps+1):
        first = n == 1
        scale = (1. if first else 1.5)/dt
        weights_hist = [(1, 1.)] if first else [(1, 2.), (2, -0.5)]
        extrap = velocities[-1] if first else 2*velocities[-1]-velocities[-2]
        if first or not corrected:
            shift = shifts[-1] + dt*(mean @ velocities[-1])
        else:
            shift = (4*shifts[-1]-shifts[-2]+2*dt*(mean @ extrap))/3
        shift_max = max(shift_max, np.max(np.abs(shift)))
        assert shift_max < graph_radius
        x, area, grad = geometry(shift)
        mesh_v = (x-vertices[-1])/dt if first else (3*x-4*vertices[-1]+vertices[-2])/(2*dt)
        adv = (basis @ extrap) - lam @ mesh_v[tri]
        delta = np.zeros(2) if first or corrected else mean @ (velocities[-1]-velocities[-2])/2
        mismatch = max(mismatch, np.linalg.norm(qw @ adv[0] - delta))
        a, div = mixed_matrices(area, grad, adv)
        rhs = sum(fac*(mass(np.sqrt(area*areas[-j])) @ velocities[-j])
                  for j, fac in weights_hist) / dt
        u = mix_solve(scale*mass(area)+a, div, rhs)
        # On the translating triangle all area factors divide out.
        c = lam.T @ (qw[:, None] * (adv[0] @ grad[0].T))
        spin_rhs = spin_mass @ sum(fac*spin[-j] for j, fac in weights_hist) / dt
        w = np.linalg.solve(scale*spin_mass + (c-c.T)/2, spin_rhs)
        err = np.sqrt((w-ones) @ spin_mass @ (w-ones))
        peak_error = max(peak_error, err)
        shifts.append(shift)
        vertices.append(x)
        areas.append(area)
        velocities.append(u)
        spin.append(w)
    assert mismatch < 2e-11
    return peak_error, (mean @ velocities[-1])[0], shift_max, mismatch, velocities[-1]


if __name__ == "__main__":
    print(f"Free velocity DOFs {nv}, pressure DOFs {len(div0)-1}, graph bound {graph_radius:.6g}")
    rows = []
    for corrected in (False, True):
        label = "extrapolated_BDF2" if corrected else "original"
        runs = [(n, *run(n, corrected)) for n in (16, 32, 64, 128, 256, 512)]
        last_w, last_du = None, None
        for k, (n, err, end_v, peak_x, defect, u) in enumerate(runs):
            order = np.log2(last_w/err) if last_w is not None and not corrected else ""
            du = rate = ""
            if k+1 < len(runs):
                d = u - runs[k+1][-1]
                du = np.sqrt(d @ mass(areas0) @ d)
                if last_du is not None:
                    rate = np.log2(last_du/du)
                last_du = du
            row = [label, n, T/n, err, order, end_v, peak_x, defect, du, rate]
            rows.append(row)
            print(*row)
            last_w = err
    with Path(__file__).with_name("spin_errors.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["rule", "N", "dt", "max_rms_w_error", "w_order", "mean_u1_T",
                         "max_shift_infty", "mean_identity_defect", "u_self_diff", "u_self_order"])
        writer.writerows(rows)
