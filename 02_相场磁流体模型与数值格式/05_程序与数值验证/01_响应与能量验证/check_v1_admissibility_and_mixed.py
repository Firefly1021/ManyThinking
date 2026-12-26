"""Stability/admissibility and exact mixed realization; no error analysis.

The negative-kappa tests use the full bounded-domain v1 prototype. Mixed
matrix tests use a local MAC incidence pattern and generic local coupling:
they establish algebra/structure, not a new FHD spatial discretization.
"""
from pathlib import Path
import json
import numpy as np
from check_complete_factorized import Complete


def equilibrium_identity():
    rng=np.random.default_rng(20261022)
    residual=0.
    bound_excess=-1e99
    for _ in range(1000):
        rp,rt=10**rng.uniform(-1,1,2)
        delta=10**rng.uniform(-2,0)
        chi=rng.uniform(0,2)
        a,b=rng.normal(size=(2,3))
        q2=b@b+delta*delta
        beta_dir=b@b/q2
        rho=rt+(rp-rt)*beta_dir
        equilibrium=rp*chi/rho*b
        defect=a-equilibrium
        direct=rt+rp*chi-(rp-rt)*(a@b)/q2
        rebuilt=rt*(1+rp*chi/rho)-(rp-rt)*(defect@b)/q2
        lower=rt*(1+rp*chi/rho)-abs(rp-rt)*np.linalg.norm(defect)/(2*delta)
        residual=max(residual,abs(direct-rebuilt))
        bound_excess=max(bound_excess,lower-direct)
    assert residual<1e-10 and bound_excess<1e-10
    return dict(cases=1000,maximum_identity_residual=residual,maximum_lower_bound_excess=bound_excess)


def negative_kappa_steps():
    model=Complete(3.)
    model.space.params['field_frequency']=0.
    s=model.space
    q=s.root.copy() # phase=1
    u=np.zeros(s.nv)
    m=(s.root*np.array([[3.2],[0.]])).reshape(-1)
    state=np.concatenate([q,u,m])
    eta=s.params['perpendicular_rate']
    old_energy=model.energy(0,state)
    ha=model.background(0)
    e=np.sqrt(model.mu)*s.gradient_basis.T@(eta*ha)
    rows=[]
    for dt in [.01,.05,.1]:
        new,r=model.step(0,dt,state,state)
        gamma=max(0.,-r['minimum_kappa'])
        rate=gamma+eta/2
        theta=dt*rate
        En=model.energy(dt,new)
        bound=((1+theta)*old_energy+dt*(e@e)/(2*eta))/(1-theta)
        assert r['minimum_kappa']<0 and theta<=.5
        assert En<=bound+1e-10
        rows.append(dict(dt=dt,minimum_kappa=r['minimum_kappa'],gamma=gamma,step_growth_parameter=theta,
            minimum_guaranteed_magnetic_coercivity=1-dt*gamma/2,
            old_energy=float(old_energy),new_energy=float(En),energy_bound=float(bound),
            energy_balance_residual=r['energy_balance_residual'],
            magnetic_constraint_residual=r['magnetic_constraint_residual']))
    return rows


def conservative_coefficient_checks():
    exact=Complete(.5)
    conservative=Complete(.5)
    conservative.conservative_stability_bound=True
    state=exact.initial()
    rows=[]
    for dt in [.01,.2,1.,3.]:
        _,old=exact.step(0,dt,state,state)
        _,new=conservative.step(0,dt,state,state)
        assert new['phase_stabilizer']>=old['phase_stabilizer']-1e-12
        rows.append(dict(dt=dt,original_stabilizer=old['phase_stabilizer'],conservative_stabilizer=new['phase_stabilizer'],
            energy_balance_residual=new['energy_balance_residual'],
            mass_residual=new['phase_mass_residual'],magnetic_constraint_residual=new['magnetic_constraint_residual']))
    return rows


def mac_operators(n):
    # Velocity DOFs are internal faces, wall-normal face velocities eliminated.
    # Drop one pressure row solely to fix its gauge.
    edges=[]
    for j in range(n):
        for i in range(n-1):
            edges.append((j*n+i,j*n+i+1))
    for j in range(n-1):
        for i in range(n):
            edges.append((j*n+i,(j+1)*n+i))
    D=np.zeros((n*n,len(edges)))
    for k,(first,second) in enumerate(edges):
        D[first,k]=1
        D[second,k]=-1
    D=D[:-1]
    # Local weak coupling C, with a gradient portion and a local face mixing.
    mix=np.zeros((len(edges),len(edges)))
    for cell in range(n*n):
        incident=[k for k,pair in enumerate(edges) if cell in pair]
        for j in range(len(incident)-1):
            i,k=incident[j],incident[j+1]
            mix[i,k]+=.07
            mix[k,i]-=.07
    C=(np.eye(len(edges))+mix)@D.T
    weights=1+.1*np.sin(np.arange(len(edges)))
    M=np.diag(weights)
    K0=D@(np.diag(1+.2*np.cos(np.arange(len(edges)))))@D.T
    return M,D,C,K0


def mixed_checks(n):
    rng=np.random.default_rng(n)
    M,D,C,K0=mac_operators(n)
    nv,npres=D.shape[1],D.shape[0]
    nmag=K0.shape[0]
    alpha=.13
    Zpp=np.zeros((npres,npres))
    saddle=np.block([[M,D.T],[D,Zpp]])
    # Reference only: materialize the constrained mass inverse.
    Rv=np.linalg.solve(saddle,np.vstack([np.eye(nv),np.zeros((npres,nv))]))[:nv]
    Rv=(Rv+Rv.T)/2
    Km=K0+alpha*alpha*C.T@Rv@C
    b=rng.normal(size=nmag)
    direct=np.linalg.solve(Km,b)
    mixed=np.block([[K0,alpha*C.T,np.zeros((nmag,npres))],
                    [-alpha*C,M,D.T],
                    [np.zeros((npres,nmag)),D,Zpp]])
    answer=np.linalg.solve(mixed,np.concatenate([b,np.zeros(nv+npres)]))
    assert np.linalg.norm(answer[:nmag]-direct)<1e-9
    assert np.linalg.norm(D@answer[nmag:nmag+nv])<1e-9
    # Phase+chemical pair retains only second-order native blocks, plus a
    # constrained mass response. This is an algebraic equivalence test.
    T=C.T
    mobility=.3
    H=.015*K0-.1*np.eye(nmag)
    dt=.1
    f0=rng.normal(size=nmag)
    phase_rhs=rng.normal(size=nmag)
    Mob=mobility*np.eye(nmag)+alpha*T@Rv@T.T
    d=np.linalg.solve(np.eye(nmag)/dt+Mob@H,phase_rhs-Mob@f0)
    W=f0+H@d
    sq=np.sqrt(alpha)
    phase_mixed=np.block([
        [np.eye(nmag)/dt,mobility*np.eye(nmag),sq*T,np.zeros((nmag,npres))],
        [-H,np.eye(nmag),np.zeros((nmag,nv)),np.zeros((nmag,npres))],
        [np.zeros((nv,nmag)),-sq*T.T,M,D.T],
        [np.zeros((npres,nmag)),np.zeros((npres,nmag)),D,Zpp]])
    pa=np.linalg.solve(phase_mixed,np.concatenate([phase_rhs,f0,np.zeros(nv+npres)]))
    pdiff=np.linalg.norm(pa[:2*nmag]-np.concatenate([d,W]))
    assert pdiff<1e-9
    # Projection dropping changes the method, even if both matrices are SPD.
    local=K0+alpha*alpha*C.T@np.linalg.solve(M,C)
    wrong=np.linalg.solve(local,b)
    return dict(cells=n*n,magnetic_unknowns=nmag,velocity_response_unknowns=nv,pressure_response_unknowns=npres,
        magnetic_schur_vs_mixed_difference=float(np.linalg.norm(answer[:nmag]-direct)),
        constrained_velocity_divergence=float(np.linalg.norm(D@answer[nmag:nmag+nv])),
        phase_pair_vs_mixed_difference=float(pdiff),
        projected_vs_unprojected_solution_difference=float(np.linalg.norm(wrong-direct)),
        explicit_scalar_schur_nnz=int(np.count_nonzero(np.abs(Km)>1e-12)),
        mixed_magnetic_nnz=int(np.count_nonzero(np.abs(mixed)>1e-12)),
        mixed_magnetic_dimension=mixed.shape[0],
        note='Local incidence-pattern algebra only; not a full ferrofluid FE implementation or timing comparison.')


if __name__=='__main__':
    result=dict(equilibrium_coefficient_identity=equilibrium_identity(),negative_kappa_full_model=negative_kappa_steps(),
                conservative_coefficient_checks=conservative_coefficient_checks(),
                mixed_operator_checks=[mixed_checks(4),mixed_checks(8)])
    out=Path(__file__).with_name('v1-admissibility-and-mixed-checks.json')
    out.write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf-8')
    print(out.read_text(encoding='utf-8'))
