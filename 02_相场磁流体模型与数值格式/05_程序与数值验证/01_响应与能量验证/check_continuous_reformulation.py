"""Check the fixed model's scalar-baseline magnetostatic reformulation.

Original variables only. Continuous identities, exact midpoint constraint
propagation, and the signed power defect of one explicit sequential trial.
The sequential trial is not asserted to be the final stable full scheme.
"""
from pathlib import Path
import json
import numpy as np
from bounded_response_model import BoundedModel


def local_apply(rates,value):
    aa,ab,dd=rates
    n=len(aa)
    if value.ndim==2:
        aa,ab,dd=aa[:,None],ab[:,None],dd[:,None]
    return np.concatenate([aa*value[:n]+ab*value[n:],ab*value[:n]+dd*value[n:]],axis=0)


def coefficients(a,b,phase,p,beta):
    radius2=np.sum(b*b,axis=0)+p['regularization']**2
    phi=np.clip(phase,0.,1.)
    theta=phi**2*(3-2*phi)
    chi=theta*p['chi0']/(1+np.sqrt(radius2)/p['saturation_scale'])
    alpha=np.sum(a*b,axis=0)/radius2
    ell=p['parallel_rate']*chi-(p['parallel_rate']-p['perpendicular_rate'])*alpha
    ja=(a[1]**2,-a[0]*a[1],a[0]**2)
    tensor=(ell+beta*ja[0],beta*ja[1],ell+beta*ja[2])
    return ell,ja,tensor


def pointwise_identity():
    rng=np.random.default_rng(102209)
    maximum=0.
    for _ in range(1000):
        rp,rt,beta=10**rng.uniform(-2,2,size=3)
        m,h=rng.normal(size=(2,3))
        phi=rng.uniform(-.2,1.2)
        theta=np.clip(phi,0.,1.)**2*(3-2*np.clip(phi,0.,1.))
        radius2=h @ h+.2**2
        chi=.4*theta/(1+np.sqrt(radius2))
        rr=rt*np.eye(3)+(rp-rt)*np.outer(h,h)/radius2
        jm=(m @ m)*np.eye(3)-np.outer(m,m)
        direct=-rr @ m+rp*chi*h-beta*np.cross(m,np.cross(m,h))
        ell=rp*chi-(rp-rt)*(m @ h)/radius2
        reformulated=-rt*m+ell*h+beta*jm @ h
        error=float(np.linalg.norm(direct-reformulated)/max(1.,np.linalg.norm(direct)))
        maximum=max(maximum,error)
    assert maximum<1e-12
    return {'samples':1000,'max_scaled_reaction_identity_error':maximum}


def midpoint_checks():
    s=BoundedModel()
    p=s.params
    gg=s.gradient_basis
    beta=.35
    m0=s.initial()[s.nv:]
    u0=s.initial()[:s.nv]
    a=m0.reshape(2,s.cells)/s.root
    phase=.65+.15*np.cos(2*np.pi*s.x)
    background=lambda t:(s.background(t)*s.root).reshape(-1)
    bb=s.coupling(a)+np.einsum('jab,cb->caj',s.transports,m0.reshape(2,s.cells)).reshape(2*s.cells,s.nv)
    w=u0.copy()
    transport=bb @ w
    rng=np.random.default_rng(102210)
    rows=[]
    for perturb in (False,True):
        phi0=-gg.T @ m0
        if perturb:
            phi0=phi0+.01*rng.normal(size=s.npotential)
        h0=background(0.)+gg @ phi0
        constraint0=phi0+gg.T @ m0
        for dt in (.01,.2,1.,3.):
            rate=2/dt
            b=(background(dt/2)+gg @ phi0).reshape(2,s.cells)/s.root
            ell,ja,tensor=coefficients(a,b,phase,p,beta)
            matrix=(rate+p['perpendicular_rate'])*np.eye(s.npotential)+gg.T @ local_apply(tensor,gg)
            rhs=((rate-p['perpendicular_rate'])*phi0-gg.T @ local_apply(tensor,gg @ phi0)
                 +2*gg.T @ transport-gg.T @ local_apply(tensor,background(0.)+background(dt)))
            phin=np.linalg.solve(matrix,rhs)
            hn=background(dt)+gg @ phin
            mn=((rate-p['perpendicular_rate'])*m0-2*transport+local_apply(tensor,h0+hn))/(rate+p['perpendicular_rate'])
            constraintn=phin+gg.T @ mn
            factor=(rate-p['perpendicular_rate'])/(rate+p['perpendicular_rate'])
            recurrence_error=float(np.linalg.norm(constraintn-factor*constraint0))
            # Original scalar-mass magnetic equation and original endpoint constraint.
            dense_tensor=np.block([[np.diag(tensor[0]),np.diag(tensor[1])],
                                   [np.diag(tensor[1]),np.diag(tensor[2])]])
            full=np.block([[(rate+p['perpendicular_rate'])*np.eye(2*s.cells),-local_apply(tensor,gg)],
                           [gg.T,np.eye(s.npotential)]])
            full_rhs=np.concatenate([(rate-p['perpendicular_rate'])*m0-2*transport
                                     +local_apply(tensor,h0+background(dt)),factor*constraint0])
            direct=np.linalg.solve(full,full_rhs)
            difference=float(np.linalg.norm(direct-np.concatenate([mn,phin])))
            assert recurrence_error<1e-10
            assert difference<1e-10
            eigen=float(np.linalg.eigvalsh(matrix)[0])
            bound=rate+p['perpendicular_rate']+float(ell.min())
            assert eigen>=bound-1e-10
            row={'initial_constraint_perturbed':perturb,'dt':dt,
                 'potential_symmetric_residual':float(np.linalg.norm(matrix-matrix.T)),
                 'potential_min_eigenvalue':eigen,'pointwise_scalar_coercivity_bound':bound,
                 'constraint_recurrence_factor':factor,
                 'constraint_recurrence_error':recurrence_error,'full_endpoint_system_difference':difference}
            if not perturb:
                assert np.linalg.norm(constraintn)<1e-10
                spin=np.einsum('j,jil->il',w,s.velocity_spins)
                au=p['viscosity']*s.stiffness+spin
                un=np.linalg.solve(rate*np.eye(s.nv)+au,(rate*np.eye(s.nv)-au) @ u0-bb.T @ (h0+hn))
                uavg=.5*(u0+un)
                havg=.5*(h0+hn)
                increment=.5*(un @ un-u0 @ u0+hn @ hn-h0 @ h0)
                dissipation=dt*(p['viscosity']*(uavg @ s.stiffness @ uavg)
                    +np.tile(p['perpendicular_rate']+ell,2)*havg @ havg
                    +beta*(havg @ local_apply(ja,havg)))
                external=(background(dt)-background(0.)+.5*dt*p['perpendicular_rate']*(background(0.)+background(dt))) @ havg
                lag=dt*(bb @ (w-uavg)) @ havg
                identity=increment+dissipation-external-lag
                assert abs(identity)<1e-10
                row['endpoint_constraint_residual']=float(np.linalg.norm(constraintn))
                row['sequential_power_balance_residual']=float(identity)
                row['sequential_lag_work_signed']=float(lag)
            rows.append(row)
    return rows


def uniform_rhs(t,m,p):
    h=.5*np.array([np.cos(1.2*t),np.sin(1.2*t)])-m
    q2=h @ h+p['regularization']**2
    rr=p['perpendicular_rate']*np.eye(2)+(p['parallel_rate']-p['perpendicular_rate'])*np.outer(h,h)/q2
    phi=.6
    chi=phi**2*(3-2*phi)*p['chi0']/(1+np.sqrt(q2)/p['saturation_scale'])
    return -rr @ m+p['parallel_rate']*chi*h-.35*np.cross(np.append(m,0.),np.cross(np.append(m,0.),np.append(h,0.)))[:2]


def uniform_integrate(steps,reference=False,total=.5):
    p=BoundedModel().params
    dt=total/steps
    rate=2/dt
    m=np.array([.15,.08])
    previous=None
    for j in range(steps):
        t=j*dt
        if reference:
            k1=uniform_rhs(t,m,p)
            k2=uniform_rhs(t+dt/2,m+dt*k1/2,p)
            k3=uniform_rhs(t+dt/2,m+dt*k2/2,p)
            k4=uniform_rhs(t+dt,m+dt*k3,p)
            m+=dt*(k1+2*k2+2*k3+k4)/6
            continue
        a=m+.5*dt*uniform_rhs(t,m,p) if previous is None else 1.5*m-.5*previous
        ha0=.5*np.array([np.cos(1.2*t),np.sin(1.2*t)])
        han=.5*np.array([np.cos(1.2*(t+dt)),np.sin(1.2*(t+dt))])
        b=.5*np.array([np.cos(1.2*(t+dt/2)),np.sin(1.2*(t+dt/2))])-a
        _,_,tensor=coefficients(a[:,None],b[:,None],np.array([.6]),p,.35)
        kk=np.array([[tensor[0][0],tensor[1][0]],[tensor[1][0],tensor[2][0]]])
        mn=np.linalg.solve((rate+p['perpendicular_rate'])*np.eye(2)+kk,
                          (rate-p['perpendicular_rate'])*m+kk @ (ha0-m+han))
        previous,m=m,mn
    return m


if __name__=='__main__':
    identity=pointwise_identity()
    midpoint=midpoint_checks()
    fine=uniform_integrate(2048,reference=True)
    ref_error=float(np.linalg.norm(fine-uniform_integrate(1024,reference=True)))
    assert ref_error<1e-10
    temporal=[]
    previous=None
    for steps in (8,16,32,64,128):
        error=float(np.linalg.norm(uniform_integrate(steps)-fine))
        row={'steps':steps,'magnetization_error':error}
        if previous is not None:
            row['observed_order']=float(np.log2(previous/error))
        previous=error
        temporal.append(row)
    assert temporal[-1]['observed_order']>1.8
    result={'scope':'Fixed-model continuous scalar-baseline reformulation. No extra unknown or eta term. Frozen midpoint endpoint checks and uniform invariant-subcase accuracy; sequential lag power is retained, not called stable full scheme.',
            'reaction_identity':identity,'midpoint_constraint_and_power_checks':midpoint,
            'uniform_reference_1024_vs_2048_difference':ref_error,'uniform_temporal_convergence':temporal}
    Path(__file__).with_name('continuous-reformulation-checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(result,ensure_ascii=False,indent=2))
