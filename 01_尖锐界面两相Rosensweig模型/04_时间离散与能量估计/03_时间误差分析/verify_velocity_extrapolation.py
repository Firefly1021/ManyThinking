"""Compare three ALE time rules on exactly the same moving inclusion.

Run in this directory with Python 3 and NumPy. The companion verify_spin.py
defines the seven triangles, Galerkin matrices, initial data and two controls.
Only the small translating-inclusion calculation is performed here.
"""
from pathlib import Path
import csv
import verify_spin as fe
import check_coefficients as cert
import numpy as np


def check_divergence_obstruction():
    """Prove that B'(0)[V'(0)]u0 is nonzero for the nominal exact data.

    Evaluate over F_1009. The unit-viscosity stiffness is rescaled by 1/20.
    Assembling the two derivative columns uses the same ordering of pressure
    tests as in the exact companion check, with 1-based rows 4 and 5.
    """
    assert fe.NU == fe.V0 == 0.05
    mass, stiff, div, mean, _, _ = cert.assemble([0, 0])
    n, m = cert.n, cert.m
    saddle = [row+[r[i] for r in div] for i, row in enumerate(mass)]
    saddle += [r+[0]*m for r in div]
    y = cert.solve(saddle, mean[0]+[0]*m)
    v, pressure = y[:n], y[n:]
    nu = cert.inv(20)
    scale = cert.inv(20)*cert.inv(cert.dot(mean[0], v)) % cert.P
    velocity = [scale*r % cert.P for r in cert.mv(mean, v)]
    _, _, _, _, geom, bprime = cert.assemble(velocity)
    accel = scale*(-nu*cert.dot(v, cert.mv(stiff, v))
                   + cert.dot(v, cert.mv(geom, v))
                   - cert.dot(pressure, cert.mv(bprime, v))) % cert.P
    first = cert.mv(cert.assemble([1, 0])[-1], v)
    second = cert.mv(cert.assemble([0, 1])[-1], v)
    minor = (first[3]*second[4]-first[4]*second[3]) % cert.P
    print("Residues of V1'(0) and derivative minor:", accel, minor)
    assert accel == 47 and minor == 839 and scale != 0


def velocity_only(nsteps):
    """Euler coordinates, with the two old nodal velocities extrapolated.

    The inclusion moves by translation. The only other mesh vertices are the
    three fixed outer corners. Thus at time j, a^j has the mean velocity V^j
    at all three inner vertices and zero elsewhere. There are no extension DOFs.
    """
    dt = fe.T/nsteps
    shift = np.zeros(2)
    areas, u, w = [fe.areas0], [fe.u0], [fe.ones]
    max_err, max_shift, mismatch = 0., 0., 0.
    for n in range(1, nsteps+1):
        first = n == 1
        alpha = (1. if first else 1.5)/dt
        hist = [(1, 1.)] if first else [(1, 2.), (2, -0.5)]
        star = u[-1] if first else 2*u[-1]-u[-2]
        # Keep the old coordinate step. Only the advecting mesh velocity changes.
        shift += dt*(fe.mean @ u[-1])
        max_shift = max(max_shift, np.max(np.abs(shift)))
        assert max_shift < fe.graph_radius
        x, area, grad = fe.geometry(shift)
        a_star = np.zeros_like(x)
        a_star[:3] = fe.mean @ star
        adv = (fe.basis @ star) - fe.lam @ a_star[fe.tri]
        mismatch = max(mismatch, np.linalg.norm(fe.qw @ adv[0]))
        a, div = fe.mixed_matrices(area, grad, adv)
        rhs = sum(fac*(fe.mass(np.sqrt(area*areas[-j])) @ u[-j])
                  for j, fac in hist)/dt
        new_u = fe.mix_solve(alpha*fe.mass(area)+a, div, rhs)
        c = fe.lam.T @ (fe.qw[:, None]*(adv[0] @ grad[0].T))
        rhs_w = fe.spin_mass @ sum(fac*w[-j] for j, fac in hist)/dt
        new_w = np.linalg.solve(alpha*fe.spin_mass + (c-c.T)/2, rhs_w)
        diff = new_w-fe.ones
        max_err = max(max_err, np.sqrt(diff @ fe.spin_mass @ diff))
        areas = [areas[-1], area]
        u, w = [u[-1], new_u], [w[-1], new_w]
    assert mismatch < 2e-11 and max_err < 2e-10
    return max_err, (fe.mean @ u[-1])[0], max_shift, mismatch, u[-1]


def main():
    check_divergence_obstruction()
    sizes = (16, 32, 64, 128, 256, 512, 1024, 2048)
    results = []
    for rule, method in (("Euler_x_BDF2_of_x", lambda n: fe.run(n, False)),
                         ("Euler_x_extrapolated_a", velocity_only),
                         ("BDF2_x_extrapolated_a", lambda n: fe.run(n, True))):
        print(rule, flush=True)
        runs = [method(n) for n in sizes]
        mass0 = fe.mass(fe.areas0)
        prev = None
        for n, coarse, fine in zip(sizes, runs, runs[1:]):
            diff = coarse[-1]-fine[-1]
            error = np.sqrt(diff @ mass0 @ diff)
            order = np.log2(prev/error) if prev is not None else ""
            results.append([rule, n, 2*n, fe.T/n, coarse[0], error, order,
                            coarse[1], coarse[2], coarse[3]])
            print(n, coarse[0], error, order, flush=True)
            prev = error
    path = Path(__file__).with_name("velocity_extrapolation.csv")
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.writer(output)
        writer.writerow(["rule", "N", "comparison_N", "dt", "max_rms_spin_error",
                         "u_final_L2_reference_difference", "u_observed_order",
                         "mean_u1_T", "max_nodal_shift", "mean_identity_residual"])
        writer.writerows(results)


if __name__ == "__main__":
    main()
