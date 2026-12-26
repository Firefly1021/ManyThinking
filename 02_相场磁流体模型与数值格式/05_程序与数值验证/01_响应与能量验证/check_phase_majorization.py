"""A priori increment bound and original quartic-energy inequality.

The graph Laplacian has nonpositive off-diagonals, zero row sums, and equal
cell volumes. These structural conditions matter for the oscillation proof.
"""
import json
from pathlib import Path
import numpy as np


def F(q):
    return q*q*(1-q)**2


def f(q):
    return 4*(q-.5)**3-(q-.5)


def fp(q):
    return 12*(q-.5)**2-1


def neumann_graph(n):
    incidence=np.zeros((n-1,n))
    for j in range(n-1):
        incidence[j,j]=-1
        incidence[j,j+1]=1
    return n*n*incidence.T@incidence


def step(q,dt,K,transport=None,eps=.2,mobility=.3,lam=1.):
    n=len(q)
    P=np.eye(n)-np.ones((n,n))/n
    transport=np.zeros(n) if transport is None else transport
    assert abs(transport.mean())<1e-10
    c=mobility*lam/eps
    # transport is the already known div(s*w), not an evolved field.
    g=-transport-mobility*lam*eps*K@q-c*P@f(q)
    oscillation=float(np.ptp(g))
    A=float(np.max(np.abs(4*q-2)))
    rho=min(2*dt*oscillation,np.cbrt(oscillation/c))
    S0=max(0.,.5-1/(2*c*dt))
    S=S0+A*rho+rho*rho
    H=lam*(eps*K/2+np.diag(fp(q)/2+S)/eps)
    dq=np.linalg.solve(np.eye(n)/dt+mobility*P@H,g)
    new=q+dq
    W=lam*(eps*K@(q+dq/2)+(f(q)+(fp(q)/2+S)*dq)/eps)
    RF=lam/eps*np.sum(F(new)-F(q)-(f(q)+(fp(q)/2+S)*dq)*dq)/n
    def energy(q):
        return lam*(eps*q@K@q/2+F(q).sum()/eps)/n
    # Energy balance: delta E + tau M ||PW||^2 = -tau (div(s*w),W)+RF.
    work=-dt*np.dot(transport,W)/n
    diss=dt*mobility*np.dot(P@W,P@W)/n
    difference=energy(new)-energy(q)
    result=dict(rho=float(rho),S=float(S),max_increment=float(np.max(np.abs(dq))),
        mass_residual=float(abs(dq.mean())),energy_change=float(difference),
        energy_inequality_excess=float(difference+diss-work),
        balance_residual=float(abs(difference+diss-work-RF)),
        phase_chain_defect=float(RF),
        linear_equation_residual=float(np.linalg.norm(dq/dt+transport+mobility*P@W,np.inf)),
        bound_excess=float(np.max(np.abs(dq))-rho),
        denominator_lower=float(1/dt+c*(S-.5)))
    return new,result


def random_checks():
    rng=np.random.default_rng(20261022)
    K=neumann_graph(9)
    results=[]
    for _ in range(450):
        q=rng.uniform(-.5,1.5,9)
        transport=rng.normal(size=9)*rng.uniform(0,4)
        transport-=transport.mean()
        dt=10**rng.uniform(-5,2)
        _,r=step(q,dt,K,transport,eps=.1,mobility=.7,lam=1.3)
        results.append(r)
    return dict(cases=len(results),dt_range=[1e-5,1e2],
        max_bound_excess=max(r['bound_excess'] for r in results),
        max_mass_residual=max(r['mass_residual'] for r in results),
        max_energy_inequality_excess=max(r['energy_inequality_excess'] for r in results),
        max_balance_residual=max(r['balance_residual'] for r in results),
        max_linear_equation_residual=max(r['linear_equation_residual'] for r in results))


def convergence():
    n=12
    K=neumann_graph(n)
    x=(np.arange(n)+.5)/n
    q0=.5+.13*np.cos(np.pi*x)+.04*np.cos(2*np.pi*x)
    eps,mobility,lam=.2,.3,1.
    def rhs(q):
        bulk=f(q)
        return -mobility*lam*(eps*K@q+(bulk-bulk.mean())/eps)
    T=.2
    def reference(steps):
        q=q0.copy()
        dt=T/steps
        for _ in range(steps):
            k1=rhs(q)
            k2=rhs(q+dt*k1/2)
            k3=rhs(q+dt*k2/2)
            k4=rhs(q+dt*k3)
            q+=dt*(k1+2*k2+2*k3+k4)/6
        return q
    ref1=reference(4096)
    ref=reference(8192)
    rows=[]
    previous=None
    for steps in [16,32,64,128,256,512]:
        dt=T/steps
        q=q0.copy()
        max_energy_change=-1e99
        for _ in range(steps):
            q,r=step(q,dt,K,eps=eps,mobility=mobility,lam=lam)
            max_energy_change=max(max_energy_change,r['energy_change'])
        error=float(np.linalg.norm(q-ref)/np.sqrt(n))
        rows.append(dict(steps=steps,error=error,order=None if previous is None else float(np.log2(previous/error)),max_energy_change=max_energy_change))
        previous=error
    return dict(reference_refinement_difference=float(np.linalg.norm(ref-ref1)/np.sqrt(n)),rows=rows,note='Fixed graph temporal convergence only; no full PDE or coupled-flow convergence theorem.')


def previous_failure():
    K=np.array([[1.,-1.],[-1.,1.]])
    q=np.array([.6,.4])
    qnew,r=step(q,.5,K,eps=.1,mobility=1.,lam=1.)
    r['phase_old']=q.tolist()
    r['phase_new']=qnew.tolist()
    return r


def uniform_equilibrium():
    _,r=step(np.ones(7)*.37,100.,neumann_graph(7))
    return r


if __name__=='__main__':
    from check_complete_candidate import full_abstract_balance
    result=dict(random_checks=random_checks(),previous_failure=previous_failure(),
        uniform_equilibrium=uniform_equilibrium(),convergence=convergence(),
        full_sequential_balance=full_abstract_balance(phase_majorization=True))
    assert result['random_checks']['max_bound_excess']<1e-10
    assert result['random_checks']['max_energy_inequality_excess']<1e-9
    assert result['random_checks']['max_balance_residual']<1e-8
    assert result['previous_failure']['energy_change']<0
    assert result['convergence']['rows'][-1]['order']>1.95
    assert result['full_sequential_balance']['phase_chain_defect']<=0
    assert result['full_sequential_balance']['energy_balance_residual']<1e-10
    output=Path(__file__).with_name('phase-majorization-checks.json')
    output.write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf-8')
    print(output.read_text(encoding='utf-8'))
