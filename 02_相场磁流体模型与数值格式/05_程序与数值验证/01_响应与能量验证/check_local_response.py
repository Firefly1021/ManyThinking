"""Verify exact local-response elimination, including variable coefficients."""
from pathlib import Path
import json
import numpy as np


def local_variable_coefficient_check():
    n = 24
    x = 2*np.pi*np.arange(n)/n
    dx = 2*np.pi/n
    eye = np.eye(n)
    shift = np.roll(eye, 1, axis=1)
    derivative = (shift-shift.T)/(2*dx)
    laplace_positive = (2*eye-shift-shift.T)/(dx*dx)
    coefficient = np.diag(1+0.2*np.sin(x))
    relaxation = np.diag(0.4+0.1*np.cos(x))
    viscosity = 0.13
    rng = np.random.default_rng(781)
    initial = rng.normal(size=(2, n))
    rows = []
    generator = np.block([
        [-viscosity*laplace_positive, derivative @ coefficient],
        [coefficient @ derivative, -relaxation],
    ])

    for tau in (0.01, 0.3, 1.0, 10.0):
        rate = 2/tau
        # Q is diagonal. Its inverse is componentwise division, not an elliptic solve.
        qinverse = np.diag(1/(rate+np.diag(relaxation)))
        velocity_matrix = rate*eye + viscosity*laplace_positive - derivative @ coefficient @ qinverse @ coefficient @ derivative
        rhs = rate*initial[0] + derivative @ coefficient @ qinverse @ (rate*initial[1])
        u_mid = np.linalg.solve(velocity_matrix, rhs)
        q_mid = qinverse @ (rate*initial[1] + coefficient @ derivative @ u_mid)
        recovered = 2*np.array([u_mid, q_mid])-initial

        monolithic = np.linalg.solve(np.eye(2*n)-tau*generator/2,
                                    (np.eye(2*n)+tau*generator/2) @ initial.reshape(-1)).reshape(2, n)
        difference = float(np.linalg.norm(recovered-monolithic))
        delta_energy = float((np.sum(recovered**2)-np.sum(initial**2))/2)
        dissip = float(viscosity*(u_mid @ laplace_positive @ u_mid) + q_mid @ relaxation @ q_mid)
        balance = abs(delta_energy+tau*dissip)
        symmetry = float(np.linalg.norm(velocity_matrix-velocity_matrix.T))
        least_eigenvalue = float(np.min(np.linalg.eigvalsh(velocity_matrix)))
        assert difference < 1e-11
        assert balance < 1e-10
        assert symmetry < 1e-11
        assert least_eigenvalue > 0
        rows.append({"tau": tau, "difference_from_coupled_CN": difference,
                     "energy_increment": delta_energy, "energy_balance_residual": balance,
                     "velocity_matrix_symmetry_residual": symmetry,
                     "velocity_matrix_smallest_eigenvalue": least_eigenvalue})
    return rows


def temporal_accuracy():
    # Single Fourier mode of u_t = nu*u_xx + c*q_x, q_t = c*u_x - gamma*q.
    nu, c, gamma, k = 0.13, 1.2, 0.4, 2.0
    generator = np.array([[-nu*k*k, 1j*c*k], [1j*c*k, -gamma]])
    initial = np.array([1+0.2j, -0.3+0.1j])
    eigvalues, eigvectors = np.linalg.eig(generator)
    exact = eigvectors @ (np.exp(eigvalues)*np.linalg.solve(eigvectors, initial))
    results = []
    for steps in (16, 32, 64, 128):
        tau = 1/steps
        u, q = initial.copy()
        rate = 2/tau
        qblock = rate+gamma
        denominator = rate+(nu+c*c/qblock)*k*k
        for _ in range(steps):
            u_mid = (rate*u+(1j*c*k/qblock)*rate*q)/denominator
            q_mid = (rate*q+1j*c*k*u_mid)/qblock
            u, q = 2*u_mid-u, 2*q_mid-q
        error = float(np.linalg.norm(np.array([u,q])-exact))
        row = {"steps": steps, "error_against_exact_mode": error}
        if results:
            row["observed_order"] = float(np.log2(results[-1]["error_against_exact_mode"]/error))
        results.append(row)
    assert results[-1]["observed_order"] > 1.99
    return results


if __name__ == "__main__":
    result = {"scope": "Linear local-response systems, including variable coupling and relaxation. Not the full ferrofluid model.",
              "variable_coefficients": local_variable_coefficient_check(),
              "temporal_accuracy": temporal_accuracy()}
    Path(__file__).with_name("local-response-checks.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))
