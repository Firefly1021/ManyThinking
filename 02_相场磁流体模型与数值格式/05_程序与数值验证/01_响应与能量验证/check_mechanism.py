"""Small algebra and time-discretization checks; not a ferrofluid solver."""
from pathlib import Path
import json
import numpy as np


def make_problem(dim, seed):
    rng = np.random.default_rng(seed)
    raw = rng.normal(size=(dim, dim, dim))
    tensors = 0.25 * (raw - raw.transpose(0, 2, 1))
    damping = np.diag(np.linspace(0.05, 0.2, dim))
    initial = rng.normal(scale=0.4, size=(2, dim))

    def transport(a):
        return np.einsum("k,kij->ij", a, tensors)

    def original(y):
        u, v = y
        return np.array([
            -transport(u) @ u + transport(v) @ v - damping @ u,
            -transport(u) @ v + transport(v) @ u - damping @ v,
        ])

    def transformed(z):
        return np.array([
            -transport(z[1]) @ z[0] - damping @ z[0],
            -transport(z[0]) @ z[1] - damping @ z[1],
        ])

    return rng, transport, damping, initial, original, transformed


def rk4(f, y, h):
    k1 = f(y)
    k2 = f(y + 0.5 * h * k1)
    k3 = f(y + 0.5 * h * k2)
    k4 = f(y + h * k3)
    return y + h * (k1 + 2*k2 + 2*k3 + k4) / 6


def check_problem(dim, seed):
    rng, transport, damping, initial, original, transformed = make_problem(dim, seed)
    max_equivalence = 0.0
    for _ in range(25):
        y = rng.normal(size=(2, dim))
        z = np.array([y[0] + y[1], y[0] - y[1]])
        dy = original(y)
        dz = np.array([dy[0] + dy[1], dy[0] - dy[1]])
        max_equivalence = max(max_equivalence, float(np.linalg.norm(dz - transformed(z))))

    reference = initial.copy()
    for _ in range(8192):
        reference = rk4(original, reference, 1/8192)

    eye = np.eye(dim)

    def run(steps):
        h = 1 / steps
        z = np.array([initial[0] + initial[1], initial[0] - initial[1]])
        previous = None
        residual = 0.0
        max_increase = -float("inf")
        for _ in range(steps):
            # Known coefficients only; this predictor has no extra evolution law.
            predicted = z + 0.5*h*transformed(z) if previous is None else 1.5*z - 0.5*previous
            new = np.empty_like(z)
            for component in range(2):
                block = transport(predicted[1-component]) + damping
                new[component] = np.linalg.solve(eye + 0.5*h*block, (eye - 0.5*h*block) @ z[component])
            midpoint = 0.5 * (new + z)
            energy_increment = 0.25 * (np.sum(new*new) - np.sum(z*z))
            dissipation = 0.5 * sum(w @ damping @ w for w in midpoint)
            residual = max(residual, abs(energy_increment + h*dissipation))
            max_increase = max(max_increase, energy_increment)
            previous, z = z, new
        final = np.array([0.5*(z[0]+z[1]), 0.5*(z[0]-z[1])])
        return {"steps": steps, "error": float(np.linalg.norm(final-reference)),
                "max_energy_balance_residual": float(residual),
                "max_energy_increment": float(max_increase)}

    convergence = [run(n) for n in (16, 32, 64, 128)]
    for i in range(1, len(convergence)):
        convergence[i]["observed_order"] = float(np.log2(convergence[i-1]["error"] / convergence[i]["error"]))
    large_step = run(1)
    assert max_equivalence < 1e-12
    assert all(row["max_energy_balance_residual"] < 1e-12 for row in convergence + [large_step])
    assert all(row["max_energy_increment"] <= 1e-12 for row in convergence + [large_step])
    assert convergence[-1]["observed_order"] > 1.9
    return {"dimension_per_field": dim, "equivalence_residual": max_equivalence,
            "convergence": convergence, "large_step_energy_check": large_step}


def negative_checks():
    # A diagonal diffusion matrix and the field-exchange matrix fail to commute
    # when diffusivities differ: no common diagonalizing field transformation.
    exchange = np.array([[0., 1.], [1., 0.]])
    p = np.array([[1., 1.], [1., -1.]])
    unequal = np.diag([1., 3.])
    transformed = p @ unequal @ np.linalg.inv(p)
    assert np.allclose(transformed, [[2., -1.], [-1., 2.]])

    # The simplest triangular factorization of a midpoint increment on rotation
    # gives this matrix. Its spectral radius exceeds one beyond |tau*omega|=2.
    r = 3.0
    factorized = np.array([[1-r*r/2, -r+r**3/4], [r, 1-r*r/2]])
    radius = float(np.max(np.abs(np.linalg.eigvals(factorized))))
    assert radius > 1
    return {"unequal_diffusivities_transformed": transformed.tolist(),
            "commutator_norm": float(np.linalg.norm(exchange @ unequal - unequal @ exchange)),
            "naive_triangular_factorization_rotation_r": r,
            "naive_triangular_factorization_spectral_radius": radius}


if __name__ == "__main__":
    result = {
        "scope": "Finite-dimensional bilinear models only; no PDE convergence or ferrofluid applicability established.",
        "positive_checks": [check_problem(2, 193), check_problem(5, 194)],
        "negative_checks": negative_checks(),
    }
    output = Path(__file__).with_name("checks.json")
    output.write_text(json.dumps(result, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(result, ensure_ascii=False, indent=2))
