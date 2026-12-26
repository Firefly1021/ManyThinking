"""Direct composition of phase, viscous and magnetic exchange substeps.

Reuses spaces, original model data and energy from the previous prototype,
but none of v1's response corrections, Gram term or step implementation.
Only algebra, original-energy balances and constraints are checked here.
No temporal/spatial error or efficiency experiment is performed.
"""
from pathlib import Path
import json
import numpy as np
from check_complete_factorized import Complete, bulk, force, derivative
from check_continuous_reformulation import coefficients, local_apply


class ExchangeSplit(Complete):
    def frozen(self,t,dt,prediction):
        s=self.space
        qp,up,mp=self.split(prediction)
        phip=qp/s.root
        hp=(self.background(t+dt/2)-self.project(mp)).reshape(2,s.cells)/s.root
        ell,ja,L=coefficients(mp.reshape(2,s.cells)/s.root,hp,phip,s.params,self.beta)
        Cp=-self.Z.T@self.phase_transport(phip)
        B=self.coupling(mp)
        Cm=np.sqrt(self.mu)*s.gradient_basis.T@B
        V=s.params['viscosity']*s.stiffness+np.einsum('j,jil->il',up,s.velocity_spins)
        Dm=s.params['perpendicular_rate']*np.eye(s.npotential)
        Dm+=s.gradient_basis.T@local_apply(L,s.gradient_basis)
        return dict(Cp=Cp,B=B,Cm=Cm,V=V,Dm=Dm,L=L,
                    minimum_kappa=float(np.min(s.params['perpendicular_rate']+ell)))

    def phase(self,state,sigma,Cp):
        s=self.space
        q0,u0,m0=self.split(state)
        Q=q0/s.root
        M=self.mobility*np.eye(self.Z.shape[1])+sigma/2*Cp@Cp.T
        mplus=self.mobility+sigma/2*np.sum(Cp*Cp)
        step_parameter=sigma*mplus*self.lam/self.eps
        assert step_parameter<=1+1e-13
        f0=self.Z.T@self.chemical(q0)
        known_rhs=Cp@u0
        # Upper bound only: no extra projected-mass solve to select S.
        Rbar=self.gamma*(np.linalg.norm(known_rhs)+mplus*np.linalg.norm(f0))/self.mobility
        rho=2*sigma*mplus*Rbar
        S=np.max(np.abs(4*Q-2))*rho+rho*rho
        H=self.lam*(self.eps*self.Z.T@self.phaseK@self.Z/2+
                     self.Z.T@((derivative(Q)/2)[:,None]*self.Z)/self.eps)
        H+=self.lam*S/self.eps*np.eye(self.Z.shape[1])
        d=np.linalg.solve(np.eye(self.Z.shape[1])/sigma+M@H,known_rhs-M@f0)
        W=f0+H@d
        U=u0-sigma/2*Cp.T@W
        un=2*U-u0
        qn=q0+self.Z@d
        dphysical=self.Z@d/s.root
        RF=self.lam/self.eps*(s.mass@(
            bulk(Q+dphysical)-bulk(Q)
            -(force(Q)+(derivative(Q)/2+S)*dphysical)*dphysical))
        before=self.lam*(self.eps*q0@self.phaseK@q0/2+s.mass@bulk(Q)/self.eps)+u0@u0/2
        after=self.lam*(self.eps*qn@self.phaseK@qn/2+s.mass@bulk(qn/s.root)/self.eps)+un@un/2
        diss=sigma*self.mobility*(W@W)
        balance=after-before+diss-RF
        # Independently compare with the original coupled midpoint stage.
        n=self.Z.shape[1]
        original=np.block([[np.eye(n)/sigma,self.mobility*np.eye(n),-Cp],
                           [-H,np.eye(n),np.zeros((n,s.nv))],
                           [np.zeros((s.nv,n)),sigma/2*Cp.T,np.eye(s.nv)]])
        direct=np.linalg.solve(original,np.concatenate([np.zeros(n),f0,u0]))
        eq=np.linalg.norm(direct-np.concatenate([d,W,U]))
        assert abs(balance)<2e-10 and RF<2e-10
        assert np.max(np.abs(dphysical))<=rho+1e-10
        assert eq<2e-9
        row=dict(kind='phase',energy_change=float(after-before),dissipation=float(diss),
                 phase_defect=float(RF),balance_residual=float(abs(balance)),
                 step_parameter=float(step_parameter),stabilizer=float(S),
                 increment_bound=float(rho),increment_maximum=float(np.max(np.abs(dphysical))),
                 original_vs_reduced_difference=float(eq))
        return np.concatenate([qn,un,m0]),row

    def viscous(self,state,sigma,V):
        q,u,m=self.split(state)
        U=np.linalg.solve(np.eye(self.space.nv)+sigma/2*V,u)
        un=2*U-u
        change=(un@un-u@u)/2
        diss=sigma*(U@V@U)
        residual=abs(change+diss)
        assert residual<2e-10
        return np.concatenate([q,un,m]),dict(kind='viscous',energy_change=float(change),
            dissipation=float(diss),phase_defect=0.,balance_residual=float(residual))

    def magnetic(self,t,dt,state,op):
        s=self.space
        q,u0,m0=self.split(state)
        G=s.gradient_basis
        alpha=dt/2
        rp=s.params['perpendicular_rate']
        ha0,han=self.background(t),self.background(t+dt)
        h0=ha0-self.project(m0)
        e=np.sqrt(self.mu)*G.T@((han-ha0)/dt+rp*(ha0+han)/2)
        z0=np.sqrt(self.mu)*G.T@h0
        Cm,Dm,B,L=op['Cm'],op['Dm'],op['B'],op['L']
        K=np.eye(s.npotential)+alpha*Dm+alpha*alpha*Cm@Cm.T
        z=np.linalg.solve(K,z0+alpha*e+alpha*Cm@u0)
        U=u0-alpha*Cm.T@z
        H=G@z/np.sqrt(self.mu)
        un=2*U-u0
        mn=((1-alpha*rp)*m0+dt*(local_apply(L,H)-B@U))/(1+alpha*rp)
        hn=han-self.project(mn)
        hmid_error=np.linalg.norm((h0+hn)/2-H)
        before=u0@u0/2+self.mu*h0@h0/2
        after=un@un/2+self.mu*hn@hn/2
        diss=dt*(z@Dm@z)
        work=dt*(e@z)
        residual=abs(after-before+diss-work)
        original=np.block([[np.eye(s.nv),alpha*Cm.T],
                           [-alpha*Cm,np.eye(s.npotential)+alpha*Dm]])
        direct=np.linalg.solve(original,np.concatenate([u0,z0+alpha*e]))
        eq=np.linalg.norm(direct-np.concatenate([U,z]))
        assert residual<2e-10 and hmid_error<2e-10 and eq<2e-9
        constraint=np.linalg.norm(G.T@(hn+mn-han))
        row=dict(kind='magnetic',energy_change=float(after-before),dissipation=float(diss),
                 external_work=float(work),phase_defect=0.,balance_residual=float(residual),
                 midpoint_constraint_residual=float(hmid_error),
                 endpoint_constraint_residual=float(constraint),
                 original_vs_reduced_difference=float(eq),
                 minimum_kappa=op['minimum_kappa'])
        return np.concatenate([q,un,mn]),row

    def step(self,t,dt,state,prediction):
        op=self.frozen(t,dt,prediction)
        gamma=max(0.,-op['minimum_kappa'])
        assert dt*gamma<2
        rows=[]
        out,row=self.phase(state,dt/2,op['Cp']);rows.append(row)
        out,row=self.viscous(out,dt/2,op['V']);rows.append(row)
        out,row=self.magnetic(t,dt,out,op);rows.append(row)
        out,row=self.viscous(out,dt/2,op['V']);rows.append(row)
        out,row=self.phase(out,dt/2,op['Cp']);rows.append(row)
        q0,_,_=self.split(state)
        qn,_,mn=self.split(out)
        change=self.energy(t+dt,out)-self.energy(t,state)
        diss=sum(r['dissipation'] for r in rows)
        defect=sum(r['phase_defect'] for r in rows)
        work=sum(r.get('external_work',0.) for r in rows)
        residual=abs(change+diss-work-defect)
        mass=abs(self.space.root@(qn-q0))
        assert residual<2e-10 and mass<2e-10
        row=dict(energy_change=float(change),balance_residual=float(residual),
                 total_dissipation=float(diss),phase_defect=float(defect),external_work=float(work),
                 minimum_kappa=op['minimum_kappa'],mass_residual=float(mass),
                 maximum_stage_balance_residual=max(r['balance_residual'] for r in rows),
                 magnetic_constraint_residual=rows[2]['endpoint_constraint_residual'],
                 magnetic_midpoint_residual=rows[2]['midpoint_constraint_residual'],
                 maximum_phase_stabilizer=max(r.get('stabilizer',0.) for r in rows),
                 maximum_phase_step_parameter=max(r.get('step_parameter',0.) for r in rows),
                 maximum_coupled_vs_reduced_difference=max(r.get('original_vs_reduced_difference',0.) for r in rows),
                 principal_rhs_counts=dict(phase=2,viscous=2,magnetic=1),stages=rows)
        return out,row


def checks():
    stages=[]
    for amp in (0.,.5):
        model=ExchangeSplit(amp)
        state=model.initial()
        for dt in (.01,.1,.5,1.):
            new,row=model.step(0.,dt,state,state)
            row.update(field_amplitude=amp,dt=dt)
            if amp==0.:
                assert row['energy_change']<=1e-10
            stages.append(row)

    rng=np.random.default_rng(20261023)
    model=ExchangeSplit(.5)
    s=model.space
    random_rows=[]
    for _ in range(100):
        state=np.concatenate([s.root*rng.uniform(-.2,1.2,s.cells),
                              rng.uniform(-.1,.1,s.nv),
                              (s.root*rng.uniform(-.15,.15,(2,s.cells))).reshape(-1)])
        # Compute the explicit phase timestep limit from frozen C_p.
        op=model.frozen(0.,.01,state)
        cp2=np.sum(op['Cp']**2)
        limit=(4*model.eps/model.lam)/(model.mobility+
               np.sqrt(model.mobility**2+2*cp2*model.eps/model.lam))
        dt=min(10**rng.uniform(-4,0),.8*limit)
        _,row=model.step(0.,dt,state,state)
        random_rows.append(row)

    model=ExchangeSplit(0.)
    state=model.initial()
    initial=state.copy()
    previous=None
    rows=[]
    dt=1/128
    for j in range(128):
        prediction=state+dt/2*model.rhs(j*dt,state) if previous is None else 1.5*state-.5*previous
        new,row=model.step(j*dt,dt,state,prediction)
        assert row['minimum_kappa']>0 and row['energy_change']<=1e-10
        rows.append(row)
        previous,state=state,new
    trajectory=dict(steps=128,total_time=1.,maximum_energy_change=max(r['energy_change'] for r in rows),
        maximum_balance_residual=max(r['balance_residual'] for r in rows),
        maximum_mass_residual=max(r['mass_residual'] for r in rows),
        maximum_constraint_residual=max(r['magnetic_constraint_residual'] for r in rows),
        phase_L2_change=float(np.linalg.norm(state[:model.phase_dofs]-initial[:model.phase_dofs])),
        minimum_kappa=min(r['minimum_kappa'] for r in rows))
    return dict(scope='Full fixed bounded-domain quadrature model. Algebra/energy/constraints only; no error or efficiency tests.',
        stages=stages,random_stages=dict(cases=100,
            maximum_balance_residual=max(r['balance_residual'] for r in random_rows),
            maximum_constraint_residual=max(r['magnetic_constraint_residual'] for r in random_rows),
            maximum_mass_residual=max(r['mass_residual'] for r in random_rows),
            maximum_coupled_vs_reduced_difference=max(r['maximum_coupled_vs_reduced_difference'] for r in random_rows),
            minimum_kappa=min(r['minimum_kappa'] for r in random_rows),
            maximum_phase_step_parameter=max(r['maximum_phase_step_parameter'] for r in random_rows)),
        no_field_trajectory=trajectory,
        not_established=['PDE convergence','discrete full magnetization bound',
                         'unconditional phase energy stability','sparse FE cost advantage',
                         'new numerical temporal order result'])


if __name__=='__main__':
    result=checks()
    output=Path(__file__).with_name('exchange-splitting-checks.json')
    output.write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k!='stages'},indent=2,ensure_ascii=False))
