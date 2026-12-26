"""Check an exact equilibrium-centred factorization of the original RHS.

Only the pointwise reaction is studied. The complete magnetic constraint,
transport step, and full-system energy are not replaced by this experiment.
"""
from pathlib import Path
import json
import numpy as np

ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(20261025)

def cross_matrix(a):
    x,y,z=a
    return np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])

def coefficients(phi,h,rparallel,rperp,beta,delta,chi,Hs):
    H2=h@h
    q=np.sqrt(H2+delta*delta)
    ph=np.outer(h,h)/(q*q)
    R=rperp*np.eye(3)+(rparallel-rperp)*ph
    clipped=np.clip(phi,0.,1.)
    susceptibility=clipped*clipped*(3-2*clipped)*chi/(1+q/Hs)
    rho=rperp+(rparallel-rperp)*H2/(q*q)
    c=rparallel*susceptibility/rho
    Jh=H2*np.eye(3)-np.outer(h,h)
    S=R+beta*c*Jh
    return ph,R,susceptibility,rho,c,S

results=[]
for case in range(1000):
    rparallel,rperp,delta,chi,Hs=np.exp(rng.uniform(-2.,2.,5))
    beta=float(np.exp(rng.uniform(-3.,3.)))
    phi=float(rng.uniform(-.5,1.5))
    h=rng.normal(size=3)*rng.uniform(0.,5.)
    m=rng.normal(size=3)*rng.uniform(.05,4.)
    a=rng.normal(size=3)*rng.uniform(.05,4.)
    if case%11==0: phi=0.  # Zero magnetic phase: no division by susceptibility.
    if case%13==0: h[:]=0.
    if case%17==0: beta=0.
    ph,R,chi_s,rho,c,S=coefficients(phi,h,rparallel,rperp,beta,delta,chi,Hs)
    e=m-c*h
    original=(-rparallel*(ph@m-chi_s*h)-rperp*((np.eye(3)-ph)@m)
              -beta*np.cross(m,np.cross(m,h)))
    centred=-S@e+beta*np.cross(np.cross(e,h),e)
    scale=max(1.,np.linalg.norm(original),np.linalg.norm(centred))
    identity_error=np.linalg.norm(original-centred)/scale
    assert identity_error<2e-12
    equilibrium=c*h
    eq_res=(-rparallel*(ph@equilibrium-chi_s*h)
            -rperp*((np.eye(3)-ph)@equilibrium)
            -beta*np.cross(equilibrium,np.cross(equilibrium,h)))
    assert np.linalg.norm(eq_res)<1e-9*max(1.,np.linalg.norm(equilibrium))
    balance_error=abs(e@original+e@S@e)/max(1.,abs(e@original),abs(e@S@e))
    assert balance_error<2e-12
    minimum=float(np.linalg.eigvalsh(S).min())
    assert minimum>=min(rparallel,rperp)-1e-10

    # The frozen generator preserves the same equilibrium and coercivity.
    L=S-beta*cross_matrix(np.cross(a,h))
    assert np.linalg.norm((L+L.T)/2-S)<1e-10*max(1.,np.linalg.norm(S))
    frozen=-L@e
    remainder=beta*np.cross(np.cross(m-a,h),e)
    assert np.linalg.norm(original-frozen-remainder)<1e-9*scale
    assert np.linalg.norm(-L@(equilibrium-c*h))==0.

    # Local midpoint response with fixed Phi,h only; not a coupled PDE step.
    tau=float(10**rng.uniform(-4.,2.))
    alpha=tau/2
    enew=np.linalg.solve(np.eye(3)+alpha*L,(np.eye(3)-alpha*L)@e)
    avg=(enew+e)/2
    contraction=abs((enew@enew-e@e)+2*tau*(avg@S@avg))
    contraction/=max(1.,e@e,enew@enew,2*tau*(avg@S@avg))
    assert contraction<1e-10
    assert enew@enew<=e@e+1e-9*max(1.,e@e)
    results.append(dict(identity_error=float(identity_error),
        reaction_balance_error=float(balance_error),minimum_symmetric_eigenvalue=minimum,
        midpoint_balance_error=float(contraction)))

# Compare freezing the rotation about the origin versus about the true
# reaction equilibrium: the former generally shifts the equilibrium.
h=np.array([0.,0.,1.3]); a=np.array([.4,-.2,.3])
rp,rt,beta,delta,chi,Hs=1.1,1.7,.8,.2,.4,1.
ph,R,chi_s,rho,c,S=coefficients(.7,h,rp,rt,beta,delta,chi,Hs)
origin_frozen_residual=-R@(c*h)+rp*chi_s*h+beta*np.cross(np.cross(a,h),c*h)
centred_frozen_residual=-(S-beta*cross_matrix(np.cross(a,h)))@(c*h-c*h)
assert np.linalg.norm(origin_frozen_residual)>1e-5
summary=dict(scope='Exact original reaction factorization and fixed-input local algebra only. '
                  'No coupled magnetic PDE or full-energy stability claim.',
    samples=len(results),zero_susceptibility_and_zero_field_included=True,
    maximum_original_rhs_identity_error=max(x['identity_error'] for x in results),
    maximum_reaction_balance_error=max(x['reaction_balance_error'] for x in results),
    maximum_local_midpoint_balance_error=max(x['midpoint_balance_error'] for x in results),
    example=dict(original_equilibrium=(c*h).tolist(),
        origin_frozen_equilibrium_residual=float(np.linalg.norm(origin_frozen_residual)),
        centred_frozen_equilibrium_residual=float(np.linalg.norm(centred_frozen_residual))))
(ROOT/'magnetic-rhs-centering-checks.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
print(json.dumps(summary,indent=2))
