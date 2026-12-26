"""Compare two equally linear local reactions at the same solve count.

This is a fixed-Phi,h reaction comparison, not a coupled ferrofluid benchmark.
"""
from pathlib import Path
import json
import time
import numpy as np

ROOT=Path(__file__).resolve().parent
PARAMS=dict(rparallel=1.1,rperp=1.7,beta=100.,delta=.2,chi=.4,Hs=1.)

def cross_matrix(a):
    result=np.zeros(a.shape[:-1]+(3,3))
    result[...,0,1]=-a[...,2]; result[...,0,2]=a[...,1]
    result[...,1,0]=a[...,2]; result[...,1,2]=-a[...,0]
    result[...,2,0]=-a[...,1]; result[...,2,1]=a[...,0]
    return result

def fields(phi,h,p,need_centre=True):
    H2=np.sum(h*h,axis=-1)
    q=np.sqrt(H2+p['delta']**2)
    outer=h[..., :,None]*h[...,None,:]
    R=p['rperp']*np.eye(3)+(p['rparallel']-p['rperp'])*outer/q[...,None,None]**2
    phase=np.clip(phi,0.,1.)
    chi=phase*phase*(3-2*phase)*p['chi']/(1+q/p['Hs'])
    source=p['rparallel']*chi[...,None]*h
    c=Jh=None
    if need_centre:
        rho=p['rperp']+(p['rparallel']-p['rperp'])*H2/q**2
        c=p['rparallel']*chi/rho
        Jh=H2[...,None,None]*np.eye(3)-outer
    return R,c,Jh,source

def apply(A,x): return np.einsum('...ij,...j->...i',A,x)

def step(m,a,phi,h,p,tau,centred):
    R,c,Jh,source=fields(phi,h,p,centred)
    L=R-p['beta']*cross_matrix(np.cross(a,h))
    if centred:
        damping=p['beta']*c[...,None,None]*Jh
        L=L+damping
        source=source+apply(damping,a)
    lhs=np.eye(3)+tau*L/2
    rhs=m-tau*apply(L,m)/2+tau*source
    return np.linalg.solve(lhs,rhs[...,None])[...,0]

def reaction(m,phi,h,p):
    R,c,Jh,source=fields(phi,h,p,False)
    return -apply(R,m)+source-p['beta']*np.cross(m,np.cross(m,h))

def characteristic_roots(r,k,tau):
    A=(1-tau*r/2-3*tau*k/2)/(1+tau*r/2)
    B=(tau*k/2)/(1+tau*r/2)
    return np.roots([1.,-A,-B])

phi=np.array(.7); h=np.array([0.,0.,1.3])
rows=[]; stability_table=[]
for beta in (1.,10.,100.):
    p={**PARAMS,'beta':beta}
    R,c,Jh,source=fields(phi,h,p)
    k=float(beta*c*(h@h))
    critical=1/k
    stability_table.append(dict(beta=beta,alignment_rate=k,
        direct_freezing_near_equilibrium_step_limit=critical))
    for eta in (.5,1.2):
        tau=eta/k
        roots=characteristic_roots(p['rperp'],k,tau)
        radius=float(np.max(np.abs(roots)))
        cn=float(abs((1-tau*(p['rperp']+k)/2)/(1+tau*(p['rperp']+k)/2)))
        assert (radius<1)==(eta<1)
        assert cn<=1
        eq=c*h
        initial=eq+np.array([1e-8,0.,0.])
        for centred in (False,True):
            m=initial.copy(); previous=None; peak=np.linalg.norm(m-eq)
            for n in range(100):
                a=(m+tau/2*reaction(m,phi,h,p) if previous is None
                   else (3*m-previous)/2)
                new=step(m,a,phi,h,p,tau,centred)
                peak=max(peak,float(np.linalg.norm(new-eq)))
                previous,m=m,new
            if centred:
                assert peak<=1.001e-8
            rows.append(dict(beta=beta,dimensionless_alignment_step=eta,tau=tau,
                method='centred' if centred else 'direct_freezing',
                linearized_spectral_radius=cn if centred else radius,
                steps=100,initial_distance=1e-8,
                final_distance=float(np.linalg.norm(m-eq)),
                maximum_distance=float(peak)))

# Check that linearization of the actual vector algorithm matches the
# analytically derived scalar recurrence, not only the scalar toy equation.
p={**PARAMS,'beta':100.}; R,c,Jh,source=fields(phi,h,p)
eq=c*h; k=float(p['beta']*c*(h@h)); tau=.6/k
derivative_checks=[]
for centred in (False,True):
    derivatives=[]
    eps=1e-6
    for which in (0,1):
        values=[]
        for sign in (-1,1):
            en=np.array([sign*eps if which==0 else 0.,0.,0.])
            ep=np.array([sign*eps if which==1 else 0.,0.,0.])
            a=eq+(3*en-ep)/2
            values.append(step(eq+en,a,phi,h,p,tau,centred)[0])
        derivatives.append(float((values[1]-values[0])/(2*eps)))
    if centred:
        expected=[(1-tau*(p['rperp']+k)/2)/(1+tau*(p['rperp']+k)/2),0.]
    else:
        expected=[(1-tau*p['rperp']/2-3*tau*k/2)/(1+tau*p['rperp']/2),
                  (tau*k/2)/(1+tau*p['rperp']/2)]
    assert np.max(np.abs(np.array(derivatives)-expected))<1e-8
    derivative_checks.append(dict(centred=centred,measured=derivatives,expected=expected))

# Fair batched local benchmark: both assemble coefficients and solve one
# 3x3 system per point. No predictor/external-field generation is timed.
rng=np.random.default_rng(20261026)
N=20000
phis=rng.uniform(0.,1.,N); hs=rng.normal(size=(N,3))
ms=rng.normal(size=(N,3))*.2; aa=ms+rng.normal(size=(N,3))*.01
timings={}
for centred in (False,True):
    for _ in range(2): step(ms,aa,phis,hs,PARAMS,.01,centred)
    samples=[]
    for _ in range(9):
        start=time.perf_counter()
        out=step(ms,aa,phis,hs,PARAMS,.01,centred)
        samples.append(time.perf_counter()-start)
        assert np.isfinite(out).all()
    timings['centred' if centred else 'direct_freezing']=float(np.median(samples))

summary=dict(scope='Local fixed-input comparison only, not a mesh/PDE/SAV benchmark.',
    equal_work=dict(unknowns_per_point=3,local_linear_solves_per_point=1,
        nonlinear_iterations_per_point=0,global_solve_reduction_proved=0),
    local_step_limits=stability_table,trajectories=rows,
    actual_vector_derivative_checks=derivative_checks,
    timing=dict(points=N,repeats=9,median_seconds=timings,
        centred_over_direct=timings['centred']/timings['direct_freezing']),
    caveats=['Both methods preserve the exact constant equilibrium with a consistent predictor.',
        'An arbitrary inconsistent frozen predictor is not a steady-state test of the full scheme.',
        'Removing the local stability restriction does not remove accuracy restrictions.',
        'Crank-Nicolson has weak damping of very stiff modes.',
        'Unknown magnetic-field feedback and coupled original-energy estimates are not tested.'])
(ROOT/'magnetic-rhs-cost-checks.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in summary.items() if k not in ('trajectories','actual_vector_derivative_checks')},indent=2))
print(json.dumps([r for r in rows if r['beta']==100.],indent=2))
