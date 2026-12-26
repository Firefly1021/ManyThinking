"""Audit a conditional original-energy estimate without changing the scheme.

All certificate quantities are computed before the new state is solved.
Only the existing material-rate step is called; no correction or new state.
"""
from pathlib import Path
import json
import numpy as np
from check_material_rate_candidate import MaterialRate
from check_continuous_reformulation import coefficients, local_apply

ROOT=Path(__file__).resolve().parent

def certificate(model,t,tau,state,prediction):
    s,p,Z=model.space,model.space.params,model.Z
    q,u,m=model.split(state)
    qs,v,a=model.split(prediction)
    T=model.phase_transport(qs/s.root)
    B=model.coupling(a)
    hstar=model.background(t+tau/2)-model.project(a)
    ell,ja,L=coefficients(a.reshape(2,s.cells)/s.root,
        hstar.reshape(2,s.cells)/s.root,qs/s.root,p,model.beta)
    gamma_k=max(0.,-float(np.min(p['perpendicular_rate']+ell)))
    c=np.sqrt(model.mu)*np.linalg.norm(B,'fro')
    A=np.linalg.norm(T,'fro')**2/(2*model.mobility)+c/2
    C=c+gamma_k+.5
    theta=tau*model.mobility*model.lam/(2*model.eps)
    R=np.linalg.norm(Z.T@(T@v+model.mobility*model.chemical(q)))
    rho=tau*model.gamma*R/(1-theta) if theta<1 else float('inf')
    aF=np.max(np.abs(4*q/s.root-2))
    eta=tau*model.mobility*model.lam/model.eps*(aF*rho+rho*rho)
    good=bool(theta<=.5 and eta<=.25 and tau*C<=.5)
    ha0,ha1=model.background(t),model.background(t+tau)
    S=(ha1-ha0)/tau+p['perpendicular_rate']*(ha0+ha1)/2
    return dict(T=T,B=B,L=L,gamma_k=gamma_k,c=c,A=A,C=C,theta=theta,
        R=R,rho=rho,phase_indicator=eta,magnetic_indicator=tau*C,
        good=good,external=S)

def audit_step(model,t,tau,state,prediction,cert,check_history=None):
    new,detail=model.step_new(t,tau,state,prediction)
    if new is None:
        raise AssertionError('A certified step should be coercive')
    s=model.space
    q,u,m=model.split(state); qn,un,mn=model.split(new)
    _,v,_=model.split(prediction)
    H=(model.background(t)-model.project(m)+model.background(t+tau)-model.project(mn))/2
    dq=qn-q
    increment=np.max(np.abs(dq/s.root))
    RF_bound=tau/(4*model.mobility)*np.linalg.norm(dq/tau)**2
    # Keep the original phase chemical dissipation, viscosity, and the
    # nonnegative part of the frozen magnetic reaction.
    W=model.chemical(q)+model.lam*(model.eps*model.phaseK@dq/2
        +(12*(q/s.root-.5)**2-1)*dq/(2*model.eps))
    PW=model.Z@(model.Z.T@W)
    U=(u+un)/2
    V=model.space.params['viscosity']*s.stiffness+np.einsum('j,jil->il',v,s.velocity_spins)
    Dplus=(model.mobility/2*(PW@PW)+U@V@U
        +model.mu*(H@local_apply(cert['L'],H)
          +(s.params['perpendicular_rate']+cert['gamma_k'])*(H@H)))
    E0=model.energy(t,state); E1=model.energy(t+tau,new)
    lhs=(1-tau*cert['C'])*E1+tau*Dplus
    rhs=(1+tau*cert['C'])*E0+tau*cert['A']*(v@v)
    rhs+=tau*model.mu/2*(cert['external']@cert['external'])
    scale=max(1.,abs(lhs),abs(rhs))
    if cert['good']:
        assert increment<=cert['rho']+1e-10
        assert detail['phase_remainder']<=RF_bound+1e-10
        assert Dplus>=-1e-10
        assert lhs<=rhs+2e-10*scale
    result=dict(energy_before=float(E0),energy_after=float(E1),
        known_increment_bound=float(cert['rho']),actual_increment=float(increment),
        phase_remainder=float(detail['phase_remainder']),phase_remainder_upper_bound=float(RF_bound),
        estimate_lhs=float(lhs),estimate_rhs=float(rhs),normalized_slack=float((rhs-lhs)/scale),
        positive_dissipation=float(Dplus))
    if check_history is not None:
        Ep=model.energy(t-tau,check_history)
        K=max(E0,Ep)
        recurrence_rhs=(1+tau*(4*cert['C']+16*cert['A']))*K
        recurrence_rhs+=tau*model.mu*(cert['external']@cert['external'])
        assert E1<=recurrence_rhs+1e-9*max(1.,E1,recurrence_rhs)
        result['two_step_bound_rhs']=float(recurrence_rhs)
    return new,result

model=MaterialRate(amplitude=0.)
rng=np.random.default_rng(20261024)
rows=[]; rejected=0
for case in range(80):
    state=model.initial()
    q,u,m=model.split(state)
    q[:]=model.space.root*(.5+rng.uniform(.02,.2)*np.cos(np.pi*model.space.x)
                          +rng.uniform(.01,.15)*np.cos(np.pi*model.space.y))
    u[:]=rng.normal(size=u.shape)*10**rng.uniform(-1.,.7)
    m[:]=rng.normal(size=m.shape)*np.tile(model.space.root,2)*rng.uniform(.05,.3)
    previous=state.copy()
    qp,up,mp=model.split(previous)
    up[:]=.9*u+rng.normal(size=u.shape)*.01
    mp[:]=.95*m
    prediction=(3*state-previous)/2
    for tau in (.0001,.0005,.002,.01,.05,.2,.8):
        cert=certificate(model,0.,tau,state,prediction)
        if not cert['good']:
            rejected+=1
            continue
        new,row=audit_step(model,0.,tau,state,prediction,cert,previous)
        rows.append(dict(case=case,tau=tau,theta=float(cert['theta']),
            phase_indicator=float(cert['phase_indicator']),
            magnetic_indicator=float(cert['magnetic_indicator']),**row))
assert rows

# A constant time-step trajectory: the same algebraic scheme, no adaptive
# order change. Selecting the test step requires no new-state information.
state=model.initial(); old=None; dt=.001; trajectory=[]
for n in range(100):
    t=n*dt
    pred=state+dt/2*model.rhs(t,state) if old is None else (3*state-old)/2
    cert=certificate(model,t,dt,state,pred)
    assert cert['good']
    new,row=audit_step(model,t,dt,state,pred,cert,old)
    trajectory.append(dict(A=float(cert['A']),C=float(cert['C']),**row))
    old,state=state,new

# Revisit the old increasing-energy sample using quantities known before solve.
forced_rows=[]
for amplitude in (.2,.6):
    forced_model=MaterialRate(amplitude=amplitude)
    forced_state=forced_model.initial()
    forced_old=None
    for n in range(20):
        t=n*dt
        pred=(forced_state+dt/2*forced_model.rhs(t,forced_state) if forced_old is None
              else (3*forced_state-forced_old)/2)
        cert=certificate(forced_model,t,dt,forced_state,pred)
        assert cert['good']
        new,row=audit_step(forced_model,t,dt,forced_state,pred,cert,forced_old)
        forced_rows.append(dict(amplitude=amplitude,**row))
        forced_old,forced_state=forced_state,new

saved=json.loads((ROOT/'material-rate-candidate-checks.json').read_text())
w=saved['scan']['material_rate']['worst_positive_kappa_bounded_phase']
wc=certificate(model,0.,w['tau'],np.array(w['initial_state']),np.array(w['prediction']))
summary=dict(scope='Conditional fixed-space original-energy estimate. '
             'No claim of uniform-in-mesh bounds or complete magnetization control.',
    random_steps=dict(certified=len(rows),not_certified=rejected,
        minimum_normalized_estimate_slack=min(r['normalized_slack'] for r in rows),
        largest_increment_fraction=max(r['actual_increment']/r['known_increment_bound'] for r in rows),
        certified_energy_increases=sum(r['energy_after']>r['energy_before']+1e-10 for r in rows)),
    trajectory=dict(steps=100,tau=dt,all_steps_certified=True,
        maximum_A=max(r['A'] for r in trajectory),maximum_C=max(r['C'] for r in trajectory),
        sum_gronwall_exponent=float(sum(dt*(4*r['C']+16*r['A']) for r in trajectory)),
        energy_before=trajectory[0]['energy_before'],energy_after=trajectory[-1]['energy_after']),
    forced_steps=dict(steps=len(forced_rows),amplitudes=[.2,.6],tau=dt,
        all_steps_certified=True,
        minimum_normalized_estimate_slack=min(r['normalized_slack'] for r in forced_rows)),
    old_witness=dict(tau=w['tau'],certified=wc['good'],theta=float(wc['theta']),
        phase_indicator=float(wc['phase_indicator']),magnetic_indicator=float(wc['magnetic_indicator'])),
    rows=rows)
(ROOT/'original-energy-estimate-checks.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in summary.items() if k!='rows'},indent=2))
