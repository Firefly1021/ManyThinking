"""One-pass material-rate candidate; complete fixed-space diagnostic only.

Reuse original model parameters, spaces, reaction, and energy, not v1's step.
No stabilizer, work response, Gram correction, or auxiliary evolved state.
"""
from pathlib import Path
import sys, json
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent/'01_响应与能量验证'))
from check_complete_factorized import Complete, bulk, force, derivative
from check_continuous_reformulation import coefficients, local_apply

class MaterialRate(Complete):
    def phase_transport(self, phi):
        # Pointwise kinematic map; positive drag is a quadrature multiplication
        # term, rather than a product of differentiated velocity operators.
        s = self.space
        grad = np.stack([self.dx@phi, self.dy@phi])
        T = s.root[:,None]*np.einsum('cn,cnv->nv',grad,s.velocity)
        return self.Z@(self.Z.T@T)

    def step_new(self,t,tau,state,prediction,material=True):
        s, p, Z, G = self.space, self.space.params, self.Z, self.space.gradient_basis
        q,u,m = self.split(state)
        qs,us,ms = self.split(prediction)
        alpha=tau/2
        T=self.phase_transport(qs/s.root)
        W0=self.chemical(q)
        Hq=self.lam*(self.eps*self.phaseK/2
                     +np.diag(derivative(q/s.root))/(2*self.eps))
        Aphase=np.eye(Z.shape[1])/tau+self.mobility*(Z.T@Hq@Z)
        minphase=float(np.linalg.eigvalsh(Aphase).min())
        if minphase<=1e-10:
            return None,dict(admissible=False,reason='phase coercivity',minimum=minphase)
        dq=Z@np.linalg.solve(Aphase,-Z.T@(T@us+self.mobility*W0))
        qn=q+dq
        W=W0+Hq@dq
        Dq=dq/tau
        ha0,ha1=self.background(t),self.background(t+tau)
        h0=ha0-self.project(m)
        haavg=(ha0+ha1)/2
        hs=self.background(t+alpha)-self.project(ms)
        ell,ja,L=coefficients(ms.reshape(2,s.cells)/s.root,
                             hs.reshape(2,s.cells)/s.root,qs/s.root,p,self.beta)
        B=self.coupling(ms)
        Dm=p['perpendicular_rate']*np.eye(G.shape[1])+G.T@local_apply(L,G)
        Am=np.eye(G.shape[1])+alpha*Dm
        minmag=float(np.linalg.eigvalsh(Am).min())
        if minmag<=1e-10:
            return None,dict(admissible=False,reason='magnetic coercivity',minimum=minmag)
        external=(ha1-ha0)/tau+p['perpendicular_rate']*haavg
        H=G@np.linalg.solve(Am,G.T@(h0+alpha*(B@us+external)))
        mn=((1-alpha*p['perpendicular_rate'])*m
            +tau*(local_apply(L,H)-B@us))/(1+alpha*p['perpendicular_rate'])
        hn=ha1-self.project(mn)
        V=p['viscosity']*s.stiffness+np.einsum('j,jil->il',us,s.velocity_spins)
        if material:
            Au=np.eye(s.nv)+alpha*(V+T.T@T/self.mobility)
            U=np.linalg.solve(Au,u-alpha*(T.T@Dq/self.mobility+self.mu*B.T@H))
        else:
            Au=np.eye(s.nv)+alpha*V
            U=np.linalg.solve(Au,u+alpha*(T.T@W-self.mu*B.T@H))
        un=2*U-u
        result=np.concatenate([qn,un,mn])
        RF=self.lam/self.eps*(s.mass@(
            bulk(qn/s.root)-bulk(q/s.root)
            -(force(q/s.root)+derivative(q/s.root)*dq/s.root/2)*dq/s.root))
        PW=Z@(Z.T@W)
        magnetic=p['perpendicular_rate']*(H@H)+H@local_apply(L,H)
        visc=float(U@V@U)
        if material:
            phase_diss=np.linalg.norm(Dq+T@U)**2/self.mobility
            Rcap=tau*(Dq@(T@(U-us)))/self.mobility
        else:
            phase_diss=self.mobility*(PW@PW)
            Rcap=tau*(PW@(T@(U-us)))
        Rmag=tau*self.mu*((B@(us-U))@H)
        ext=tau*self.mu*(external@H)
        change=self.energy(t+tau,result)-self.energy(t,state)
        balance=change+tau*(phase_diss+visc+self.mu*magnetic)-ext-RF-Rcap-Rmag
        info=dict(admissible=True,energy_change=float(change),external_work=float(ext),
            phase_remainder=float(RF),capillary_lag_work=float(Rcap),
            magnetic_lag_work=float(Rmag),balance_residual=float(abs(balance)),
            dissipations=dict(material_phase=float(phase_diss),viscosity=float(visc),magnetic=float(self.mu*magnetic)),
            minimum_kappa=float(np.min(p['perpendicular_rate']+ell)),
            midpoint_constraint_residual=float(np.linalg.norm(hn+h0-2*H)),
            mass_residual=float(abs(s.root@(qn-q))),
            maximum_phase=float(np.max(qn/s.root)),minimum_phase=float(np.min(qn/s.root)),
            primary_rhs_counts=dict(phase=1,magnetic_potential=1,velocity=1),
            pressure='velocity basis is divergence-free; no pressure-splitting claim')
        return result,info

def rk4(model,t,y,dt):
    f=model.rhs
    a=f(t,y); b=f(t+dt/2,y+dt*a/2); c=f(t+dt/2,y+dt*b/2); d=f(t+dt,y+dt*c)
    return y+dt*(a+2*b+2*c+d)/6


def main():
    model=MaterialRate(amplitude=0.)
    initial=model.initial()
    state=initial.copy()
    previous=None
    rows=[]
    tau=.01
    for n in range(100):
        t=n*tau
        prediction=(state+tau/2*model.rhs(t,state) if previous is None
                    else (3*state-previous)/2)
        new,info=model.step_new(t,tau,state,prediction)
        assert new is not None
        assert info['balance_residual']<1e-8
        rows.append(info)
        previous,state=state,new
    out=dict(scope='All phase/flow/magnetization terms in one energy-compatible fixed-space ODE. '
                   'Not a sparse FEM, full PDE stability proof, or physical pressure decoupling.',
             parameters=dict(physical=model.space.params,beta=model.beta,mu=model.mu,
                             eps=model.eps,lam=model.lam,mobility=model.mobility),
             trajectory=dict(steps=len(rows),tau=tau,
                 maximum_energy_change=max(x['energy_change'] for x in rows),
                 energy_increases=sum(x['energy_change']>1e-11 for x in rows),
                 maximum_balance_residual=max(x['balance_residual'] for x in rows),
                 maximum_mass_residual=max(x['mass_residual'] for x in rows),
                 maximum_constraint_residual=max(x['midpoint_constraint_residual'] for x in rows),
                 minimum_kappa=min(x['minimum_kappa'] for x in rows)))

    # Diagnose both candidate choices on complete states, not isolated oscillators.
    rng=np.random.default_rng(20261023)
    worst={True:None,False:None}
    strict_worst={True:None,False:None}
    bounded_worst={True:None,False:None}
    counts={True:[0,0,0],False:[0,0,0]}
    filtered={True:[0,0,0,0],False:[0,0,0,0]}
    for case in range(60):
        x=model.initial()
        q,u,m=model.split(x)
        q[:]=model.space.root*(.5+rng.uniform(.02,.22)*np.cos(np.pi*model.space.x)
                               +rng.uniform(.01,.16)*np.cos(np.pi*model.space.y))
        u[:]=rng.normal(size=u.shape)*10**rng.uniform(-1.,.8)
        m[:]=rng.normal(size=m.shape)*np.tile(model.space.root,2)*.2
        for tau in (.005,.02,.08,.2,.5,1.):
            pred=x+tau/2*model.rhs(0.,x)
            for material in (True,False):
                yn,info=model.step_new(0.,tau,x,pred,material)
                if yn is None:
                    counts[material][2]+=1
                    continue
                counts[material][0]+=1
                counts[material][1]+=info['energy_change']>1e-10
                assert info['balance_residual'] < 2e-7*max(1.,abs(info['energy_change']))
                if worst[material] is None or info['energy_change']>worst[material]['energy_change']:
                    worst[material]=dict(case=case,tau=tau,energy_change=info['energy_change'],
                        old_energy=float(model.energy(0,x)),new_energy=float(model.energy(tau,yn)),
                        initial_state=x.tolist(),prediction=pred.tolist(),details=info)
                if info['minimum_kappa']>=0:
                    filtered[material][0]+=1
                    filtered[material][1]+=info['energy_change']>1e-10
                    entry=dict(case=case,tau=tau,energy_change=info['energy_change'],
                        old_energy=float(model.energy(0,x)),new_energy=float(model.energy(tau,yn)),
                        initial_state=x.tolist(),prediction=pred.tolist(),details=info)
                    if strict_worst[material] is None or entry['energy_change']>strict_worst[material]['energy_change']:
                        strict_worst[material]=entry
                    if info['minimum_phase']>=0 and info['maximum_phase']<=1:
                        filtered[material][2]+=1
                        filtered[material][3]+=info['energy_change']>1e-10
                        if bounded_worst[material] is None or entry['energy_change']>bounded_worst[material]['energy_change']:
                            bounded_worst[material]=entry
    out['scan']={('material_rate' if flag else 'direct_chemical_force'):
                 dict(admissible=counts[flag][0],energy_increases=int(counts[flag][1]),
                      rejected_coercivity=counts[flag][2],worst=worst[flag],
                      positive_kappa_samples=filtered[flag][0],
                      positive_kappa_increases=int(filtered[flag][1]),
                      positive_kappa_bounded_phase_samples=filtered[flag][2],
                      positive_kappa_bounded_phase_increases=int(filtered[flag][3]),
                      worst_positive_kappa=strict_worst[flag],
                      worst_positive_kappa_bounded_phase=bounded_worst[flag]) for flag in (True,False)}

    # A fixed-space time consistency experiment; no PDE/spatial error analysis.
    T=.12
    ref=initial.copy()
    for n in range(2048):
        ref=rk4(model,n*T/2048,ref,T/2048)
    errors=[]
    for steps in (12,24,48,96):
        dt=T/steps; y=initial.copy(); old=None
        for n in range(steps):
            pred=y+dt/2*model.rhs(n*dt,y) if old is None else (3*y-old)/2
            yn,info=model.step_new(n*dt,dt,y,pred)
            assert yn is not None
            old,y=y,yn
        errors.append(dict(steps=steps,error=float(np.linalg.norm(y-ref))))
    out['fixed_space_time_check']=dict(errors=errors,observed_orders=[
        float(np.log2(errors[i]['error']/errors[i+1]['error'])) for i in range(len(errors)-1)])
    witness=bounded_worst[True]
    if witness is not None:
        x=np.array(witness['initial_state'])
        q,u,m=model.split(x); dq,du,dm=model.split(model.rhs(0.,x))
        h=model.background(0.)-model.project(m)
        dE=model.chemical(q)@dq+u@du-model.mu*h@dm
        refs=[]
        finals=[]
        for steps in (2048,4096):
            y=x.copy(); dt=witness['tau']/steps
            for n in range(steps):
                y=rk4(model,n*dt,y,dt)
            finals.append(y)
            refs.append(dict(steps=steps,final_energy=float(model.energy(witness['tau'],y))))
        out['bounded_witness_reference']=dict(initial_energy_derivative=float(dE),
            reference_runs=refs,reference_state_difference=float(np.linalg.norm(finals[0]-finals[1])),
            meaning='Same fixed-space ODE; not a PDE counterexample')
    (ROOT/'material-rate-candidate-checks.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
    compact={k:v for k,v in out.items() if k!='scan'}
    compact['scan']={k:{j:w for j,w in v.items() if not j.startswith('worst')} | {
        j:({a:b for a,b in w.items() if a not in ('initial_state','prediction')} if w else None)
        for j,w in v.items() if j.startswith('worst_positive')}
        for k,v in out['scan'].items()}
    print(json.dumps(compact,indent=2))


if __name__ == '__main__':
    main()
