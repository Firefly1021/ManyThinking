"""Independent checks of a power-paired magnetic midpoint construction.

Scope: linear stage algebra for the fixed constitutive laws; fixed-phase
temporal check of one bounded weak spatial ODE. No full two-phase/PDE claim.
The signed reaction balance is recorded without assuming dissipation.
"""
from pathlib import Path
import json
import numpy as np
from bounded_response_model import BoundedModel,PointwiseInverse


def point_apply(rates,value):
    aa,ab,dd=rates
    n=len(aa)
    if value.ndim==2:
        aa,ab,dd=aa[:,None],ab[:,None],dd[:,None]
    return np.concatenate([aa*value[:n]+ab*value[n:],ab*value[:n]+dd*value[n:]],axis=0)


def dense_point(rates):
    aa,ab,dd=rates
    return np.block([[np.diag(aa),np.diag(ab)],[np.diag(ab),np.diag(dd)]])


class PairedModel:
    def __init__(self,n=7,velocity_degree=2,potential_degree=5):
        self.space=BoundedModel(n,velocity_degree,potential_degree)
        self.beta=.35
        self.mu=1.
        self.c=1/self.space.params['chi0']

    def background(self,t):
        s=self.space
        return (s.background(t)*s.root).reshape(-1)

    def project(self,m):
        g=self.space.gradient_basis
        return g @ (g.T @ m)

    def coupling(self,m):
        s=self.space
        a=m.reshape(2,s.cells)/s.root
        return (s.coupling(a)
                +np.einsum('jab,cb->caj',s.transports,m.reshape(2,s.cells)).reshape(2*s.cells,s.nv))

    def rates(self,m_prediction,b,phase):
        s=self.space
        a=m_prediction.reshape(2,s.cells)/s.root
        rr,_=s.rates_source(b)
        ja=(a[1]**2,-a[0]*a[1],a[0]**2)
        phi=np.clip(phase,0.,1.)
        theta=phi*phi*(3-2*phi)
        p=s.params
        k=p['parallel_rate']*p['chi0']*theta/(1+np.sqrt(np.sum(b*b,axis=0)+p['regularization']**2)/p['saturation_scale'])
        kk=(k+self.beta*ja[0],self.beta*ja[1],k+self.beta*ja[2])
        qq=tuple(r+self.beta*self.c*j for r,j in zip(rr,ja))
        return rr,ja,k,kk,qq

    def rhs(self,t,state):
        s=self.space
        u,m=state[:s.nv],state[s.nv:]
        h=self.background(t)-self.project(m)
        b=h.reshape(2,s.cells)/s.root
        rr,ja,k,_,_=self.rates(m,b,np.ones(s.cells))
        bb=self.coupling(m)
        q=self.c*m-h
        spin=np.einsum('j,jil->il',u,s.velocity_spins)
        du=-s.params['viscosity']*s.stiffness @ u-spin @ u+self.mu*bb.T @ q
        dm=-bb @ u-point_apply(rr,m)+np.tile(k,2)*h-self.beta*point_apply(ja,q)
        return np.concatenate([du,dm])

    def energy(self,u,m,h):
        return .5*(u @ u)+self.mu*.5*(self.c*(m @ m)+h @ h)

    def step(self,t,dt,state,prediction,mode='coupled',phase=None,diagnostics=True):
        s=self.space
        nv=s.nv
        u0,m0=state[:nv],state[nv:]
        a=prediction[nv:]
        b=(self.background(t+dt/2)-self.project(a)).reshape(2,s.cells)/s.root
        if phase is None:
            phase=np.ones(s.cells)
        rr,ja,k,kk,qq=self.rates(a,b,phase)
        rate=2/dt
        inverse=PointwiseInverse(rate,0.,qq)
        bb=self.coupling(a)
        gg=s.gradient_basis
        ha=.5*(self.background(t)+self.background(t+dt))
        inv_b=inverse @ bb
        inv_kg=inverse @ point_apply(kk,gg)
        zz=inverse @ (rate*m0+point_apply(kk,ha))
        spin=np.einsum('j,jil->il',prediction[:nv],s.velocity_spins)
        velocity=rate*np.eye(nv)+s.params['viscosity']*s.stiffness+spin
        su=velocity+self.mu*self.c*bb.T @ inv_b
        cross=self.mu*bb.T @ (gg-self.c*inv_kg)
        lower=-gg.T @ inv_b
        potential=np.eye(s.npotential)+gg.T @ inv_kg
        rhsu=rate*u0-self.mu*bb.T @ ha+self.mu*self.c*bb.T @ zz
        rhsp=-gg.T @ zz
        prediction_phi=-gg.T @ prediction[nv:]
        if mode=='coupled':
            reduced=np.block([[su,cross],[lower,potential]])
            answer=np.linalg.solve(reduced,np.concatenate([rhsu,rhsp]))
            U,phi=answer[:nv],answer[nv:]
        elif mode=='velocity_first':
            U=np.linalg.solve(su,rhsu-cross @ prediction_phi)
            phi=np.linalg.solve(potential,rhsp-lower @ U)
        elif mode=='potential_first':
            phi=np.linalg.solve(potential,rhsp-lower @ prediction[:nv])
            U=np.linalg.solve(su,rhsu-cross @ phi)
        else:
            raise ValueError(mode)
        M=zz-inv_b @ U+inv_kg @ phi
        H=ha+gg @ phi
        un,mn=2*U-u0,2*M-m0
        out=np.concatenate([un,mn])
        if not diagnostics:
            return out,{}
        h0=self.background(t)-self.project(m0)
        hn=self.background(t+dt)-self.project(mn)
        q=self.c*M-H
        visc=s.params['viscosity']*(U @ s.stiffness @ U)
        reaction=(point_apply(rr,M)-np.tile(k,2)*H) @ q
        beta=self.beta*(q @ point_apply(ja,q))
        work=self.mu*((self.background(t+dt)-self.background(t)) @ H)
        balance=self.energy(un,mn,hn)-self.energy(u0,m0,h0)+dt*(visc+self.mu*(reaction+beta))-work
        ru=su @ U+cross @ phi-rhsu
        constraint=gg.T @ M+phi
        magnetic=rate*(M-m0)+bb @ U+point_apply(rr,M)-np.tile(k,2)*H+self.beta*point_apply(ja,q)
        row={'mode':mode,'dt':dt,'energy_balance_residual_signed':float(balance),
             'momentum_residual_norm':float(np.linalg.norm(ru)),
             'magnetic_equation_residual_norm':float(np.linalg.norm(magnetic)),
             'midpoint_constraint_residual_norm':float(np.linalg.norm(constraint)),
             'velocity_first_defect_prediction':float(dt*(ru @ U)),
             'potential_first_constraint_prediction_error':float(np.linalg.norm(
                 constraint+lower @ (prediction[:nv]-U))),
             'reaction_balance_signed':float(reaction),'beta_dissipation':float(beta),
             'B_adjoint_a_residual':float(np.linalg.norm(bb.T @ a))}
        if mode=='coupled':
            eye=np.eye(2*s.cells)
            full=np.block([[velocity,-self.mu*self.c*bb.T,self.mu*bb.T @ gg],
                           [bb,rate*eye+dense_point(qq),-point_apply(kk,gg)],
                           [np.zeros((s.npotential,nv)),gg.T,np.eye(s.npotential)]])
            rhs=np.concatenate([rate*u0-self.mu*bb.T @ ha,
                                rate*m0+point_apply(kk,ha),np.zeros(s.npotential)])
            direct=np.linalg.solve(full,rhs)
            row['full_vs_local_elimination_difference']=float(np.linalg.norm(
                direct-np.concatenate([U,M,phi])))
            row['full_unknowns']=int(full.shape[0])
            row['reduced_unknowns']=int(nv+s.npotential)
        return out,row


def rk4(model,steps,total=.2):
    state=model.space.initial()
    dt=total/steps
    for j in range(steps):
        t=j*dt
        k1=model.rhs(t,state)
        k2=model.rhs(t+dt/2,state+dt*k1/2)
        k3=model.rhs(t+dt/2,state+dt*k2/2)
        k4=model.rhs(t+dt,state+dt*k3)
        state+=dt*(k1+2*k2+2*k3+k4)/6
    return state


def integrate(model,steps,total=.2):
    state=model.space.initial()
    previous=None
    dt=total/steps
    for j in range(steps):
        prediction=(state+.5*dt*model.rhs(0.,state) if previous is None
                    else 1.5*state-.5*previous)
        new,_=model.step(j*dt,dt,state,prediction,diagnostics=False)
        previous,state=state,new
    return state


if __name__=='__main__':
    model=PairedModel()
    s=model.space
    state=s.initial()
    phase=.65+.15*np.cos(2*np.pi*s.x)
    rows=[]
    for dt in (.01,.2,1.,3.):
        prediction=state+.5*dt*model.rhs(0.,state)
        for mode in ('coupled','velocity_first','potential_first'):
            _,row=model.step(0.,dt,state,prediction,mode,phase)
            if mode=='coupled':
                assert abs(row['energy_balance_residual_signed'])<1e-10
                assert row['midpoint_constraint_residual_norm']<1e-10
                assert row['full_vs_local_elimination_difference']<1e-10
            elif mode=='velocity_first':
                assert abs(row['energy_balance_residual_signed']-row['velocity_first_defect_prediction'])<1e-10
                assert row['midpoint_constraint_residual_norm']<1e-10
            else:
                assert row['potential_first_constraint_prediction_error']<1e-10
            assert row['magnetic_equation_residual_norm']<1e-10
            assert row['beta_dissipation']>-1e-12
            rows.append(row)
    fine=rk4(model,2048)
    reference_difference=float(np.linalg.norm(fine-rk4(model,1024)))
    assert reference_difference<1e-9
    temporal=[]
    prior=None
    for steps in (8,16,32,64,128):
        error=float(np.linalg.norm(integrate(model,steps)-fine))
        row={'steps':steps,'state_L2_error':error}
        if prior is not None:
            row['observed_order']=float(np.log2(prior/error))
        temporal.append(row)
        prior=error
    assert temporal[-1]['observed_order']>1.8
    result={'scope':'Independent power-paired linear magnetic stage with beta>0, anisotropic saturation, bounded weak spaces. Temporal check uses fixed phase=1; no full two-phase evolution or spatial convergence claim.',
            'energy_scope':'Exact signed balance of E_c in original variables. No assertion that E_c is the physical free energy or that the reaction balance is nonnegative.',
            'model_parameters':{**s.params,'beta':model.beta,'c':model.c,'mu':model.mu},
            'frozen_stage_phase_range':[float(phase.min()),float(phase.max())],
            'stage_checks':rows,'reference_1024_vs_2048_difference':reference_difference,
            'fixed_phase_temporal_convergence':temporal}
    Path(__file__).with_name('power-paired-stage-checks.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(result,ensure_ascii=False,indent=2))
