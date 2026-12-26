"""Independent algebra checks for the full endpoint candidate, not a PDE proof."""
import json
from pathlib import Path
import numpy as np


def potential(x):
    return (x * x - 0.25) ** 2


def phase_probe():
    # Two cells with phase .5 +/- x, symmetric conservative Laplacian
    # eigenvalue 2. This is a semidiscrete diagnostic, not a PDE counterexample.
    eps, eigenvalue = 0.1, 2.0
    def rhs(x):
        return (1 / eps - eps * eigenvalue) * x - 4 * x ** 3 / eps
    def energy(x):
        return eps * eigenvalue * x * x / 2 + potential(x) / eps
    worst = None
    for x in np.linspace(0.001, 0.499, 250):
        for dt in np.geomspace(1e-4, 10, 180):
            a = x + dt * rhs(x) / 2
            coefficient = eps * eigenvalue + 4 * a * a / eps
            new = ((1 - dt * coefficient / 2) * x + dt * a / eps) / (1 + dt * coefficient / 2)
            change = energy(new) - energy(x)
            if worst is None or change > worst['energy_change']:
                worst = dict(x_old=float(x), dt=float(dt), predictor=float(a), x_new=float(new), energy_change=float(change), old_energy=float(energy(x)), new_energy=float(energy(new)))
    # Check the exact chain-defect identity for unrelated endpoints/predictors.
    rng = np.random.default_rng(20261022)
    residual = 0.0
    for _ in range(500):
        old, new, a = rng.normal(size=3)
        avg = (old + new) / 2
        f_linear = 4 * a * a * avg - a
        defect = (potential(new) - potential(old) - f_linear * (new - old)) / eps
        expected = (energy(new) - energy(old)) - (eps * eigenvalue * avg + f_linear / eps) * (new - old)
        residual = max(residual, abs(defect - expected))
    x, dt = 0.1, 0.5
    a = x + dt * rhs(x) / 2
    coefficient = eps * eigenvalue + 4 * a * a / eps
    new = ((1-dt*coefficient/2)*x+dt*a/eps)/(1+dt*coefficient/2)
    simple=dict(x_old=x,dt=dt,predictor=a,x_new=new,old_energy=energy(x),new_energy=energy(new),energy_change=energy(new)-energy(x))
    return dict(simple_counterexample=simple, worst_scan=worst, chain_defect_residual=residual, warning='No unconditional original-energy stability is established; positive change refutes it for this semidiscrete diagnostic.')


def full_abstract_balance(phase_majorization=False):
    # Finite-dimensional weak-form analogue: phase q, chemical W, velocity u,
    # potential phi, magnetization m; no intermediate evolved variables.
    rng = np.random.default_rng(31)
    nq, nu, nh, npot = 5, 3, 6, 2
    dt, eps, lam, mobility, mu, rp, beta = .13, .2, 1.2, .4, .8, 1.1, .35
    q = rng.uniform(.1, .9, nq)
    qp = rng.uniform(.1, .9, nq)
    u = rng.normal(size=nu)
    up = rng.normal(size=nu)
    m = rng.normal(size=nh)
    a = rng.normal(size=nh)
    w = (3*u-up)/2
    s = (3*q-qp)/2
    massproj = np.eye(nq)-np.ones((nq,nq))/nq
    z = rng.normal(size=(nq,nq))
    phaseK = massproj @ (z.T@z) @ massproj
    transport = massproj @ rng.normal(size=(nq,nu))
    # transport*w represents div(s*w); its negative adjoint is capillary force.
    fcoef = (2*s-1)**2
    H = lam*(eps*phaseK+np.diag(fcoef)/eps)
    const = lam*(-.5*fcoef-(s-.5))/eps
    qnew = np.linalg.solve(np.eye(nq)/dt+mobility*massproj@H/2,
        q/dt-transport@w-mobility*massproj@(H@q/2+const))
    qavg = (qnew+q)/2
    W = H@qavg+const
    phase_details=None
    linear_phase_force=fcoef*(qavg-.5)-(s-.5)
    if phase_majorization:
        from check_phase_majorization import neumann_graph, step, f, fp
        phaseK=neumann_graph(nq)
        qnew,phase_details=step(q,dt,phaseK,transport@w,eps=eps,mobility=mobility,lam=lam)
        qavg=(qnew+q)/2
        linear_phase_force=f(q)+(fp(q)/2+phase_details['S'])*(qnew-q)
        W=lam*(eps*phaseK@qavg+linear_phase_force/eps)
    G, _ = np.linalg.qr(rng.normal(size=(nh,npot)))
    B = rng.normal(size=(nh,nu))
    # Applied fields must be admissible gradient test fields, as in the PDE.
    Ha0, Ha1 = rng.normal(size=(2,npot)) @ G.T
    phi = -G.T@m
    h = Ha0+G@phi
    # Algebraic model of Lambda I + beta J(a), with 3-vector blocks.
    L = np.eye(nh)*.6
    for j in range(0,nh,3):
        aj = a[j:j+3]
        L[j:j+3,j:j+3] += beta*(np.dot(aj,aj)*np.eye(3)-np.outer(aj,aj))
    r = 2/dt
    phinew = np.linalg.solve((r+rp)*np.eye(npot)+G.T@L@G,
        (r-rp)*phi+2*G.T@B@w-G.T@L@(Ha0+Ha1+G@phi))
    hnew = Ha1+G@phinew
    havg = (hnew+h)/2
    mnew = ((r-rp)*m-2*B@w+L@(hnew+h))/(r+rp)
    z = rng.normal(size=(nu,nu))
    visc = z.T@z
    z = rng.normal(size=(nu,nu))
    convection = z-z.T
    A = visc+convection
    unew = np.linalg.solve(np.eye(nu)/dt+A/2,
        u/dt-A@u/2+transport.T@W-mu*B.T@havg)
    uavg=(unew+u)/2
    def F(q):
        return q*q*(1-q)**2
    def energy(q,u,h):
        return lam*(eps*q@phaseK@q/2+F(q).sum()/eps)+u@u/2+mu*h@h/2
    RF = lam/eps*np.sum(F(qnew)-F(q)-linear_phase_force*(qnew-q))
    diss = mobility*np.linalg.norm(massproj@W)**2+uavg@visc@uavg+mu*havg@(rp*np.eye(nh)+L)@havg
    # In this analogue capillary grad W = -transport.T@W.
    lag = dt*((w-uavg)@(-transport.T@W)+mu*(B@(w-uavg))@havg)
    external=mu*(Ha1-Ha0+dt*rp*(Ha0+Ha1)/2)@havg
    lhs=energy(qnew,unew,hnew)-energy(q,u,h)+dt*diss
    return dict(mass_residual=float(abs(qnew.sum()-q.sum())), constraint_residual=float(np.linalg.norm(G.T@(hnew+mnew-Ha1))), energy_balance_residual=float(abs(lhs-external-RF-lag)), phase_chain_defect=float(RF), exchange_lag_work=float(lag), external_work=float(external), phase_majorization_details=phase_details, note='Random finite-dimensional weak-form identity only; no full PDE convergence or energy theorem.')


if __name__ == '__main__':
    result=dict(phase_probe=phase_probe(), full_abstract_balance=full_abstract_balance())
    assert result['phase_probe']['chain_defect_residual']<1e-10
    assert result['phase_probe']['simple_counterexample']['energy_change']>0
    assert result['full_abstract_balance']['mass_residual']<1e-12
    assert result['full_abstract_balance']['constraint_residual']<1e-12
    assert result['full_abstract_balance']['energy_balance_residual']<1e-10
    output=Path(__file__).with_name('complete-candidate-checks.json')
    output.write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf-8')
    print(output.read_text(encoding='utf-8'))
