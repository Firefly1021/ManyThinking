"""Endpoint midpoint core after the exact continuous magnetostatic reformulation.

Only original u, m, phi are solved. The u/phi core remains coupled.
Checks the unaugmented kinetic + field energy, not a new weighted energy.
Temporal tests fix phase and are not a complete two-phase method.
"""
from pathlib import Path
import json
import numpy as np
from bounded_response_model import BoundedModel
from check_continuous_reformulation import coefficients,local_apply


class Core:
    def __init__(self,field_amplitude=.5):
        self.space=BoundedModel()
        self.space.params['field_amplitude']=field_amplitude
        self.beta=.35
        self.mu=1.

    def background(self,t):
        s=self.space
        return (s.background(t)*s.root).reshape(-1)

    def project(self,m):
        g=self.space.gradient_basis
        return g @ (g.T @ m)

    def coupling(self,m):
        s=self.space
        physical=m.reshape(2,s.cells)/s.root
        return s.coupling(physical)+np.einsum('jab,cb->caj',s.transports,m.reshape(2,s.cells)).reshape(2*s.cells,s.nv)

    def energy(self,t,state):
        s=self.space
        h=self.background(t)-self.project(state[s.nv:])
        return .5*(state[:s.nv] @ state[:s.nv]+self.mu*(h @ h))

    def rhs(self,t,state):
        s=self.space
        u,m=state[:s.nv],state[s.nv:]
        h=self.background(t)-self.project(m)
        b=h.reshape(2,s.cells)/s.root
        rates,source=s.rates_source(b)
        a=m.reshape(2,s.cells)/s.root
        ja=(a[1]**2,-a[0]*a[1],a[0]**2)
        bb=self.coupling(m)
        spin=np.einsum('j,jil->il',u,s.velocity_spins)
        du=-s.params['viscosity']*s.stiffness @ u-spin @ u-self.mu*bb.T @ h
        dm=-bb @ u-local_apply(rates,m)+source+self.beta*local_apply(ja,h)
        return np.concatenate([du,dm])

    def step(self,t,dt,state,prediction,phase=None,diagnostics=True,check_full=False):
        s=self.space
        nv=s.nv
        p=s.params
        u0,m0=state[:nv],state[nv:]
        gg=s.gradient_basis
        phi0=-gg.T @ m0
        ha0,han=self.background(t),self.background(t+dt)
        h0=ha0+gg @ phi0
        if phase is None:
            phase=np.ones(s.cells)
        a=prediction[nv:].reshape(2,s.cells)/s.root
        b=(self.background(t+dt/2)-self.project(prediction[nv:])).reshape(2,s.cells)/s.root
        ell,ja,tensor=coefficients(a,b,phase,p,self.beta)
        bb=self.coupling(prediction[nv:])
        cross=bb.T @ gg
        spin=np.einsum('j,jil->il',prediction[:nv],s.velocity_spins)
        av=p['viscosity']*s.stiffness+spin
        rate=2/dt
        au=rate*np.eye(nv)+av
        cp=(rate+p['perpendicular_rate'])*np.eye(s.npotential)+gg.T @ local_apply(tensor,gg)
        rhsu=(rate*np.eye(nv)-av) @ u0-self.mu*bb.T @ (h0+han)
        rhsp=(rate-p['perpendicular_rate'])*phi0-gg.T @ local_apply(tensor,gg @ phi0)
        rhsp+=gg.T @ bb @ u0-gg.T @ local_apply(tensor,ha0+han)
        coupled=np.block([[au,self.mu*cross],[-cross.T,cp]])
        answer=np.linalg.solve(coupled,np.concatenate([rhsu,rhsp]))
        un,phin=answer[:nv],answer[nv:]
        hn=han+gg @ phin
        mn=((rate-p['perpendicular_rate'])*m0-bb @ (u0+un)+local_apply(tensor,h0+hn))/(rate+p['perpendicular_rate'])
        out=np.concatenate([un,mn])
        if not diagnostics:
            return out,{}
        U,H=.5*(u0+un),.5*(h0+hn)
        increment=.5*(un @ un-u0 @ u0+self.mu*(hn @ hn-h0 @ h0))
        visc=p['viscosity']*(U @ s.stiffness @ U)
        signed_magnetic=np.tile(p['perpendicular_rate']+ell,2)*H @ H
        beta=self.beta*(H @ local_apply(ja,H))
        external=self.mu*((han-ha0+.5*dt*p['perpendicular_rate']*(ha0+han)) @ H)
        balance=increment+dt*(visc+self.mu*(signed_magnetic+beta))-external
        scaled=np.block([[au,np.sqrt(self.mu)*cross],[-np.sqrt(self.mu)*cross.T,cp]])
        diagonal=np.block([[(au+au.T)/2,np.zeros((nv,s.npotential))],
                           [np.zeros((s.npotential,nv)),cp]])
        row={'dt':dt,'minimum_kappa':float(np.min(p['perpendicular_rate']+ell)),
             'endpoint_constraint_residual':float(np.linalg.norm(phin+gg.T @ mn)),
             'unaugmented_energy_balance_residual':float(balance),
             'energy_change':float(increment),'external_work':float(external),
             'total_signed_dissipation':float(visc+self.mu*(signed_magnetic+beta)),
             'weighted_cross_cancellation_residual':float(np.linalg.norm((scaled+scaled.T)/2-diagonal)),
             'symmetric_core_min_eigenvalue':float(np.linalg.eigvalsh((scaled+scaled.T)/2)[0])}
        assert abs(balance)<1e-10
        assert row['endpoint_constraint_residual']<1e-10
        assert row['weighted_cross_cancellation_residual']<1e-10
        if check_full:
            full=np.block([[au,np.zeros((nv,2*s.cells)),self.mu*cross],
                           [bb,(rate+p['perpendicular_rate'])*np.eye(2*s.cells),-local_apply(tensor,gg)],
                           [np.zeros((s.npotential,nv)),gg.T,np.eye(s.npotential)]])
            fullrhs=np.concatenate([rhsu,(rate-p['perpendicular_rate'])*m0-bb @ u0+local_apply(tensor,h0+han),np.zeros(s.npotential)])
            direct=np.linalg.solve(full,fullrhs)
            difference=float(np.linalg.norm(direct-np.concatenate([un,mn,phin])))
            assert difference<1e-10
            row['full_vs_reduced_difference']=difference
            row['full_unknowns']=int(full.shape[0])
            row['coupled_velocity_potential_unknowns']=int(coupled.shape[0])
        return out,row


def integrate(model,steps,total=.5,diagnostics=False):
    state=model.space.initial()
    previous=None
    rows=[]
    dt=total/steps
    for j in range(steps):
        prediction=state+.5*dt*model.rhs(j*dt,state) if previous is None else 1.5*state-.5*previous
        new,row=model.step(j*dt,dt,state,prediction,diagnostics=diagnostics)
        if diagnostics:
            rows.append(row)
        previous,state=state,new
    return state,rows


def reference(model,steps,total=.5):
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


def exchange_counterexample():
    # Frozen conservative exchange only, not a counterexample to the full PDE.
    rows=[]
    for z in (.1,.5,1.,2.):
        update=np.array([[1-z*z/2,-z*(1-z*z/4)],[z,1-z*z/2]])
        initial=np.array([1.,0.])
        new=update @ initial
        gain=.5*(new @ new-initial @ initial)
        expected=z**4/8
        assert abs(gain-expected)<1e-12
        exact=np.linalg.solve(np.eye(2)+.5*z*np.array([[0,1],[-1,0]]),
                              (np.eye(2)-.5*z*np.array([[0,1],[-1,0]])) @ initial)
        rows.append({'coupling_times_dt':z,'sequential_energy_increase':float(gain),
                     'analytic_increase':expected,'coupled_midpoint_energy_residual':float(.5*(exact @ exact-1.))})
    return rows


if __name__=='__main__':
    stage=[]
    for amplitude in (0.,.5):
        model=Core(amplitude)
        state=model.space.initial()
        phase=.65+.15*np.cos(2*np.pi*model.space.x)
        for dt in (.01,.2,1.,3.):
            _,row=model.step(0.,dt,state,state,phase,check_full=True)
            row['field_amplitude']=amplitude
            assert row['minimum_kappa']>0
            assert row['symmetric_core_min_eigenvalue']>0
            if amplitude==0.:
                assert row['energy_change']<=1e-12
            stage.append(row)
    no_input=Core(0.)
    _,trajectory=integrate(no_input,64,total=1.,diagnostics=True)
    assert min(row['minimum_kappa'] for row in trajectory)>0
    assert max(row['energy_change'] for row in trajectory)<=1e-12
    model=Core()
    fine=reference(model,2048)
    ref_difference=float(np.linalg.norm(fine-reference(model,1024)))
    assert ref_difference<1e-9
    temporal=[]
    previous=None
    for steps in (8,16,32,64,128):
        state,_=integrate(model,steps)
        error=float(np.linalg.norm(state-fine))
        row={'steps':steps,'state_L2_error':error}
        if previous is not None:
            row['observed_order']=float(np.log2(previous/error))
        previous=error
        temporal.append(row)
    assert temporal[-1]['observed_order']>1.8
    output={'scope':'Reformulated original-variable endpoint coupled velocity/potential core, beta>0 and two-rate saturation. Exact kinetic+field energy balance; no claim of fully decoupled or complete two-phase scheme.',
            'stage_phase_scope':'Spatially varying phase used only as a frozen coefficient; no capillary/phase evolution in core checks.',
            'stage_checks':stage,
            'no_input_trajectory':{'steps':len(trajectory),'total_time':1.,
                'minimum_kappa':min(row['minimum_kappa'] for row in trajectory),
                'maximum_energy_change':max(row['energy_change'] for row in trajectory),
                'maximum_energy_balance_residual':max(abs(row['unaugmented_energy_balance_residual']) for row in trajectory)},
            'reference_1024_vs_2048_difference':ref_difference,'fixed_phase_temporal_convergence':temporal,
            'conservative_exchange_diagnostic':exchange_counterexample()}
    Path(__file__).with_name('original-energy-core-checks.json').write_text(json.dumps(output,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(output,ensure_ascii=False,indent=2))
