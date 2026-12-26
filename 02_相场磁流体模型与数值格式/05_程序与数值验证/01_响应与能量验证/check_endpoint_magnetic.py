"""Original-variable endpoint magnetic elimination: coercivity and consistency.

No intermediate evolved fields. Matrix labels represent known coefficients.
The geometric term is evaluated for both coercivity and its signed work;
no original-energy stability claim is made.
"""
from pathlib import Path
import json
import numpy as np
from bounded_response_model import BoundedModel,PointwiseInverse


def apply_local(rates,value):
    aa,ab,dd=rates
    n=len(aa)
    if value.ndim==2:
        aa,ab,dd=aa[:,None],ab[:,None],dd[:,None]
    return np.concatenate([aa*value[:n]+ab*value[n:],ab*value[:n]+dd*value[n:]],axis=0)


def matrix_local(rates):
    aa,ab,dd=rates
    return np.block([[np.diag(aa),np.diag(ab)],[np.diag(ab),np.diag(dd)]])


def eta_value(rate,rparallel,rperp):
    return 2*abs(rparallel-rperp)/(rate+min(rparallel,rperp))


def check_pointwise():
    rng=np.random.default_rng(102204)
    rows=[]
    # Equal-rate, weak/strong anisotropy, both orderings, 2D and 3D.
    for dimension in (2,3):
        for rp,rt in ((1.,1.),(.01,100.),(100.,.01),(1.1,1.7)):
            minimum=1e100
            margin_gap=1e100
            count=0
            for _ in range(120):
                rate=10**rng.uniform(-1,3)
                beta=10**rng.uniform(-3,2)
                a=10**rng.uniform(-2,.5)*rng.normal(size=dimension)
                b=10**rng.uniform(-2,1)*rng.normal(size=dimension)
                radius=np.sqrt(b @ b+.2**2)
                theta=rng.random()
                k=rp*theta*10**rng.uniform(-2,2)/(1+radius)
                rr=rt*np.eye(dimension)+(rp-rt)*np.outer(b,b)/radius**2
                ja=(a @ a)*np.eye(dimension)-np.outer(a,a)
                eta=eta_value(rate,rp,rt)
                qq=rate*np.eye(dimension)+rr+eta*beta*ja
                kk=k*np.eye(dimension)+beta*ja
                flux=np.eye(dimension)+np.linalg.solve(qq,kk)
                eigen=float(np.linalg.eigvalsh((flux+flux.T)/2)[0])
                margin=1. if rp==rt else .5
                minimum=min(minimum,eigen)
                margin_gap=min(margin_gap,eigen-margin)
                assert eigen>=margin-1e-6,(dimension,rp,rt,eigen)
                count+=1
            rows.append({'dimension':dimension,'parallel_rate':rp,'perpendicular_rate':rt,
                         'samples':count,'minimum_symmetric_flux_eigenvalue':minimum,
                         'minimum_margin_above_proven_bound':margin_gap})
    rp,rt,rate,beta=1.,100.,1.,100.
    a,b=np.array([1.,1.]),np.array([10.,0.])
    rr=rt*np.eye(2)+(rp-rt)*np.outer(b,b)/(b @ b+.2**2)
    ja=(a @ a)*np.eye(2)-np.outer(a,a)
    eta=eta_value(rate,rp,rt)
    flux0=np.eye(2)+np.linalg.solve(rate*np.eye(2)+rr,beta*ja)
    flux1=np.eye(2)+np.linalg.solve(rate*np.eye(2)+rr+eta*beta*ja,beta*ja)
    example={'rate':rate,'beta':beta,'parallel_rate':rp,'perpendicular_rate':rt,'eta':eta,
             'a':a.tolist(),'b':b.tolist(),'k':0.,
             'raw_flux_symmetric_min':float(np.linalg.eigvalsh((flux0+flux0.T)/2)[0]),
             'geometric_linearization_flux_symmetric_min':float(np.linalg.eigvalsh((flux1+flux1.T)/2)[0])}
    assert example['raw_flux_symmetric_min']<0
    assert example['geometric_linearization_flux_symmetric_min']>=.5
    return rows,example


def check_weak_endpoint():
    s=BoundedModel()
    p=s.params
    nc=s.cells
    m0=s.initial()[s.nv:]
    a=m0.copy()
    physical=a.reshape(2,nc)/s.root
    gg=s.gradient_basis
    project=lambda m: gg @ (gg.T @ m)
    background=lambda t: (s.background(t)*s.root).reshape(-1)
    beta=.35
    # Known transport/corotation forcing; no time integrator is claimed here.
    bb=s.coupling(physical)+np.einsum('jab,cb->caj',s.transports,a.reshape(2,nc)).reshape(2*nc,s.nv)
    forcing=-bb @ s.initial()[:s.nv]
    phi=.65+.15*np.cos(2*np.pi*s.x)
    theta=phi**2*(3-2*phi)
    rows=[]
    for dt in (.01,.2,1.,3.):
        rate=2/dt
        b=(background(dt/2)-project(a)).reshape(2,nc)/s.root
        rr,_=s.rates_source(b)
        ja=(physical[1]**2,-physical[0]*physical[1],physical[0]**2)
        k=p['parallel_rate']*p['chi0']*theta/(1+np.sqrt(np.sum(b*b,axis=0)+p['regularization']**2)/p['saturation_scale'])
        kk=(k+beta*ja[0],beta*ja[1],k+beta*ja[2])
        eta=eta_value(rate,p['parallel_rate'],p['perpendicular_rate'])
        qq=tuple(r+eta*beta*j for r,j in zip(rr,ja))
        inverse=PointwiseInverse(rate,0.,qq)
        h0=background(0.)-project(m0)
        rhs=rate*m0-apply_local(qq,m0)+apply_local(kk,h0)+2*forcing
        rhs_m=inverse @ (rhs+apply_local(kk,background(dt)))
        rhs_phi=-gg.T @ rhs_m
        response_gradient=inverse @ apply_local(kk,gg)
        potential=np.eye(s.npotential)+gg.T @ response_gradient
        phi_new=np.linalg.solve(potential,rhs_phi)
        mnew=rhs_m+response_gradient @ phi_new
        hnew=background(dt)+gg @ phi_new
        full=np.block([[rate*np.eye(2*nc)+matrix_local(qq),-apply_local(kk,gg)],
                       [gg.T,np.eye(s.npotential)]])
        direct=np.linalg.solve(full,np.concatenate([rhs+apply_local(kk,background(dt)),np.zeros(s.npotential)]))
        difference=float(np.linalg.norm(direct-np.concatenate([mnew,phi_new])))
        constraint=float(np.linalg.norm(gg.T @ mnew+phi_new))
        magnetic=float(np.linalg.norm(rate*mnew+apply_local(qq,mnew)-apply_local(kk,hnew)-rhs))
        H=.5*(h0+hnew)
        M=.5*(m0+mnew)
        left=.5*(hnew @ hnew-h0 @ h0)+dt*(np.tile(k,2)*H @ H+beta*(H @ apply_local(ja,H)))
        right=dt*((apply_local(rr,M) @ H)-(forcing @ H)+eta*beta*(apply_local(ja,M) @ H))+(background(dt)-background(0.)) @ H
        signed_geometry_work=float(dt*eta*beta*(apply_local(ja,M) @ H))
        balance=float(left-right)
        sym_min=float(np.linalg.eigvalsh((potential+potential.T)/2)[0])
        assert difference<1e-10
        assert constraint<1e-10
        assert magnetic<1e-10
        assert abs(balance)<1e-10
        assert sym_min>=.5-1e-10
        rows.append({'dt':dt,'eta':eta,'full_unknowns':2*nc+s.npotential,
                     'potential_unknowns':s.npotential,'local_blocks':nc,
                     'potential_symmetric_min':sym_min,'full_vs_scalar_potential_difference':difference,
                     'endpoint_constraint_residual':constraint,'endpoint_magnetic_equation_residual':magnetic,
                     'field_energy_balance_residual':balance,'geometry_work_signed':signed_geometry_work})
    return rows


def uniform_rhs(t,m,p):
    ha=.5*np.array([np.cos(1.2*t),np.sin(1.2*t)])
    h=ha-m
    radius=np.sqrt(h @ h+p['delta']**2)
    rr=p['rt']*np.eye(2)+(p['rp']-p['rt'])*np.outer(h,h)/radius**2
    theta=p['phase']**2*(3-2*p['phase'])
    k=p['rp']*p['chi']*theta/(1+radius)
    jm=(m @ m)*np.eye(2)-np.outer(m,m)
    return -rr @ m+k*h+p['beta']*jm @ h


def uniform_reference(steps,p,total=.5):
    dt=total/steps
    m=np.array([.15,.08])
    for j in range(steps):
        t=j*dt
        k1=uniform_rhs(t,m,p)
        k2=uniform_rhs(t+dt/2,m+dt*k1/2,p)
        k3=uniform_rhs(t+dt/2,m+dt*k2/2,p)
        k4=uniform_rhs(t+dt,m+dt*k3,p)
        m+=dt*(k1+2*k2+2*k3+k4)/6
    return m


def uniform_endpoint(steps,p,total=.5):
    m=np.array([.15,.08])
    previous=None
    dt=total/steps
    rate=2/dt
    eta=eta_value(rate,p['rp'],p['rt'])
    for j in range(steps):
        t=j*dt
        a=m+dt*.5*uniform_rhs(t,m,p) if previous is None else 1.5*m-.5*previous
        ham=.5*np.array([np.cos(1.2*(t+dt/2)),np.sin(1.2*(t+dt/2))])
        ha0=.5*np.array([np.cos(1.2*t),np.sin(1.2*t)])
        han=.5*np.array([np.cos(1.2*(t+dt)),np.sin(1.2*(t+dt))])
        b=ham-a
        radius=np.sqrt(b @ b+p['delta']**2)
        rr=p['rt']*np.eye(2)+(p['rp']-p['rt'])*np.outer(b,b)/radius**2
        ja=(a @ a)*np.eye(2)-np.outer(a,a)
        theta=p['phase']**2*(3-2*p['phase'])
        k=p['rp']*p['chi']*theta/(1+radius)
        qq=rate*np.eye(2)+rr+eta*p['beta']*ja
        kk=k*np.eye(2)+p['beta']*ja
        rhs=(2*rate*np.eye(2)-qq) @ m+kk @ (ha0-m)
        mn=np.linalg.solve(qq+kk,rhs+kk @ han)
        previous,m=m,mn
    return m


if __name__=='__main__':
    pointwise,example=check_pointwise()
    weak=check_weak_endpoint()
    params={'rp':1.1,'rt':1.7,'delta':.2,'chi':.4,'beta':.35,'phase':.6}
    reference=uniform_reference(2048,params)
    ref_difference=float(np.linalg.norm(reference-uniform_reference(1024,params)))
    assert ref_difference<1e-10
    temporal=[]
    previous_error=None
    for steps in (8,16,32,64,128):
        error=float(np.linalg.norm(uniform_endpoint(steps,params)-reference))
        row={'steps':steps,'magnetization_error':error}
        if previous_error is not None:
            row['observed_order']=float(np.log2(previous_error/error))
        temporal.append(row)
        previous_error=error
    assert temporal[-1]['observed_order']>1.8
    output={'scope':'Endpoint magnetic reaction/constraint elimination, beta retained. No additional evolved fields, no complete transport/momentum/phase format or original-energy stability claim.',
            'coercivity_test_scope':'Pointwise tensor checks plus bounded weak endpoint magnetic stage with prescribed known forcing.',
            'pointwise_checks':pointwise,'unregularized_flux_example':example,'weak_endpoint_checks':weak,
            'uniform_invariant_subcase_parameters':params,
            'uniform_subcase_scope':'Spatially constant phase=.6 and magnetization; u=0; h=ha-m. This is an invariant subcase of the full PDE with the selected Neumann magnetic boundary, not a two-phase interface test.',
            'reference_1024_vs_2048_difference':ref_difference,'uniform_subcase_temporal_convergence':temporal}
    Path(__file__).with_name('endpoint-magnetic-checks.json').write_text(json.dumps(output,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(output,ensure_ascii=False,indent=2))
