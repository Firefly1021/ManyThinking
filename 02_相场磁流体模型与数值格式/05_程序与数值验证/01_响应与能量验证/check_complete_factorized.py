"""Complete phase/flow/magnetization model: fixed-response factorization.

Uses energy-compatible bounded-domain polynomial/Gauss spaces, original
quartic quadrature energy and no auxiliary time-evolved states. All five
global RHS solves are counted. This is a dense fixed-space prototype, not
a proof of sparse efficiency or PDE spatial convergence.
"""
from pathlib import Path
import json
import numpy as np
from bounded_response_model import BoundedModel
from check_original_energy_core import Core
from check_continuous_reformulation import coefficients,local_apply


def bulk(q):
    return q*q*(1-q)**2


def force(q):
    return 4*(q-.5)**3-(q-.5)


def derivative(q):
    return 12*(q-.5)**2-1


class Complete(Core):
    def __init__(self,amplitude=.5):
        self.space=BoundedModel(n=5,velocity_degree=1,potential_degree=3)
        self.space.params['field_amplitude']=amplitude
        self.beta=.35
        self.mu=1.
        self.eps=.2
        self.lam=.1
        self.mobility=.3
        # A safe option for native mixed implementations: avoids an extra
        # projected-mass action solely to evaluate the phase stabilizer.
        self.conservative_stability_bound=False
        s=self.space
        nodes=(np.polynomial.legendre.leggauss(s.n)[0]+1)/2
        bary=np.array([1/np.prod(nodes[i]-np.delete(nodes,i)) for i in range(s.n)])
        deriv=np.zeros((s.n,s.n))
        for i in range(s.n):
            for j in range(s.n):
                if i!=j:
                    deriv[i,j]=bary[j]/(bary[i]*(nodes[i]-nodes[j]))
            deriv[i,i]=-deriv[i].sum()
        self.dx=np.kron(np.eye(s.n),deriv)
        self.dy=np.kron(deriv,np.eye(s.n))
        K=self.dx.T@(s.mass[:,None]*self.dx)+self.dy.T@(s.mass[:,None]*self.dy)
        self.phaseK=K/s.root[:,None]/s.root[None,:]
        Q,_=np.linalg.qr(s.root[:,None],mode='complete')
        self.Z=Q[:,1:]
        # Physical max nodal value controlled by mass-scaled L2 norm.
        self.gamma=float(np.max(np.linalg.norm(self.Z/s.root[:,None],axis=1)))
        self.phase_dofs=s.cells

    def initial(self):
        s=self.space
        phi=.5+.08*np.cos(np.pi*s.x)+.05*np.cos(np.pi*s.y)
        return np.concatenate([s.root*phi,s.initial()])

    def split(self,state):
        n=self.phase_dofs
        return state[:n],state[n:n+self.space.nv],state[n+self.space.nv:]

    def phase_transport(self,phi):
        s=self.space
        T=-(self.dx.T@(s.mass[:,None]*phi[:,None]*s.velocity[0])+
            self.dy.T@(s.mass[:,None]*phi[:,None]*s.velocity[1]))/s.root[:,None]
        # Enforce the exact constant-test constraint against roundoff.
        return self.Z@(self.Z.T@T)

    def chemical(self,q):
        s=self.space
        return self.lam*(self.eps*self.phaseK@q+s.root*force(q/s.root)/self.eps)

    def energy(self,t,state):
        q,u,m=self.split(state)
        s=self.space
        h=self.background(t)-self.project(m)
        return self.lam*(self.eps*q@self.phaseK@q/2+s.mass@bulk(q/s.root)/self.eps)+u@u/2+self.mu*h@h/2

    def rhs(self,t,state):
        # Direct original reaction, independently of the Lambda rearrangement.
        s=self.space
        p=s.params
        q,u,m=self.split(state)
        phi=q/s.root
        h=self.background(t)-self.project(m)
        hp=h.reshape(2,s.cells)/s.root
        mp=m.reshape(2,s.cells)/s.root
        radius2=np.sum(hp*hp,axis=0)+p['regularization']**2
        clipped=np.clip(phi,0,1)
        theta=clipped**2*(3-2*clipped)
        chi=theta*p['chi0']/(1+np.sqrt(radius2)/p['saturation_scale'])
        difference=p['parallel_rate']-p['perpendicular_rate']
        rates=(p['perpendicular_rate']+difference*hp[0]**2/radius2,
               difference*hp[0]*hp[1]/radius2,
               p['perpendicular_rate']+difference*hp[1]**2/radius2)
        ja=(mp[1]**2,-mp[0]*mp[1],mp[0]**2)
        B=self.coupling(m)
        T=self.phase_transport(phi)
        W=self.chemical(q)
        av=p['viscosity']*s.stiffness+np.einsum('j,jil->il',u,s.velocity_spins)
        dq=-T@u-self.mobility*self.Z@(self.Z.T@W)
        du=-av@u+T.T@W-self.mu*B.T@h
        dm=-B@u-local_apply(rates,m)+p['parallel_rate']*np.tile(chi,2)*h+self.beta*local_apply(ja,h)
        return np.concatenate([dq,du,dm])

    def step(self,t,dt,state,prediction,diagnostics=True,check_full=False):
        s=self.space
        p=s.params
        Z=self.Z
        G=s.gradient_basis
        q0,u0,m0=self.split(state)
        qp,up,mp=self.split(prediction)
        phi=q0/s.root
        phim=qp/s.root
        alpha=dt/2
        ha0,han=self.background(t),self.background(t+dt)
        h0=ha0-self.project(m0)
        haavg=(ha0+han)/2
        ap=mp.reshape(2,s.cells)/s.root
        bp=(self.background(t+alpha)-self.project(mp)).reshape(2,s.cells)/s.root
        ell,ja,L=coefficients(ap,bp,phim,p,self.beta)
        B=self.coupling(mp)
        Cp=-Z.T@self.phase_transport(phim)
        Cm=np.sqrt(self.mu)*G.T@B
        av=p['viscosity']*s.stiffness+np.einsum('j,jil->il',up,s.velocity_spins)
        A=np.eye(s.nv)+alpha*av
        R=np.linalg.solve(A,u0) # Fluid RHS 1.
        Dm=p['perpendicular_rate']*np.eye(s.npotential)+G.T@local_apply(L,G)
        Km=np.eye(s.npotential)+alpha*Dm+alpha*alpha*Cm@Cm.T
        external=np.sqrt(self.mu)*G.T@((han-ha0)/dt+p['perpendicular_rate']*haavg)
        bm=np.sqrt(self.mu)*G.T@h0+alpha*external+alpha*Cm@R
        zr=np.linalg.solve(Km,bm) # Magnetic RHS 1.
        E=alpha*alpha*Cm@Cp.T
        b=Cp@R-alpha*Cp@Cm.T@zr
        Mob=self.mobility*np.eye(Z.shape[1])+alpha*Cp@Cp.T
        f0=Z.T@self.chemical(q0)
        g=b-Mob@f0
        # A priori, fixed-space L2-to-Linf bound. Frobenius is a cheap
        # upper bound and does not require a spectral solve.
        mplus=self.mobility+alpha*np.sum(Cp*Cp)
        rhsnorm=(np.linalg.norm(b)+mplus*np.linalg.norm(f0)
                 if self.conservative_stability_bound else np.linalg.norm(g))
        rhsbound=self.gamma*rhsnorm/self.mobility
        rho=min(2*dt*mplus*rhsbound,np.cbrt(self.eps*rhsbound/self.lam))
        S0=max(0.,.5-self.eps/(2*dt*self.lam*mplus))
        S=S0+np.max(np.abs(4*phi-2))*rho+rho*rho
        H0=self.lam*(self.eps*Z.T@self.phaseK@Z/2+
                     Z.T@((derivative(phi)/2)[:,None]*Z)/self.eps)
        Hphase=H0+self.lam*S/self.eps*np.eye(Z.shape[1])
        dq=np.linalg.solve(np.eye(Z.shape[1])/dt+Mob@Hphase,g) # Phase RHS.
        W=f0+Hphase@dq
        zn=np.linalg.solve(Km,bm-E@W) # Magnetic RHS 2: midpoint field.
        F=Cp.T@W+Cm.T@zn
        U=np.linalg.solve(A,u0-alpha*F) # Fluid RHS 2.
        qn=q0+Z@dq
        un=2*U-u0
        H=G@zn/np.sqrt(self.mu)
        hn=2*H-h0
        mn=((1-alpha*p['perpendicular_rate'])*m0+
            dt*(local_apply(L,H)-B@R+alpha*B@F))/(1+alpha*p['perpendicular_rate'])
        result=np.concatenate([qn,un,mn])
        if not diagnostics:
            return result,{}
        dphysical=Z@dq/s.root
        linearforce=force(phi)+(derivative(phi)/2+S)*dphysical
        RF=self.lam/self.eps*(s.mass@(bulk(phi+dphysical)-bulk(phi)-linearforce*dphysical))
        response=dt*(alpha*(F@F)-F@(R-U))
        crossforce=Cm@Cp.T@W
        factor=dt*alpha*(crossforce@(zr-zn))
        visc=p['viscosity']*(U@s.stiffness@U)
        magnetic=(np.tile(p['perpendicular_rate']+ell,2)*H)@H+self.beta*(H@local_apply(ja,H))
        diss=self.mobility*(W@W)+visc+self.mu*magnetic
        external_work=dt*(external@zn)
        energychange=self.energy(t+dt,result)-self.energy(t,state)
        balance=energychange+dt*diss+response+factor-external_work-RF
        phinew=G.T@(hn-han)
        row=dict(dt=dt,phase_stabilizer=float(S),rho=float(rho),maximum_phase_increment=float(np.max(np.abs(dphysical))),
                 minimum_kappa=float(np.min(p['perpendicular_rate']+ell)),energy_change=float(energychange),
                 energy_balance_residual=float(abs(balance)),external_work=float(external_work),
                 phase_chain_defect=float(RF),response_dissipation=float(response),factorization_dissipation=float(factor),
                 phase_mass_residual=float(abs(s.root@(qn-q0))),magnetic_constraint_residual=float(np.linalg.norm(phinew+G.T@mn)),
                 mean_chemical_residual=float(abs(s.root@(Z@W))),
                 fluid_rhs_solves=2,magnetic_rhs_solves=2,phase_rhs_solves=1)
        assert abs(balance)<5e-10
        assert RF<1e-10 and response>-1e-10 and factor>-1e-10
        assert row['maximum_phase_increment']<=rho+1e-9
        assert row['phase_mass_residual']<1e-10
        assert row['magnetic_constraint_residual']<1e-10
        if check_full:
            n=Z.shape[1]
            KinvE=np.linalg.solve(Km,E)
            matrix=np.block([[np.eye(n)/dt,Mob+E.T@KinvE/alpha,E.T/alpha],
                             [-Hphase,np.eye(n),np.zeros((n,s.npotential))],
                             [np.zeros((s.npotential,n)),E,Km]])
            direct=np.linalg.solve(matrix,np.concatenate([Cp@R,f0,bm]))
            row['sequential_vs_coupled_scalar_difference']=float(np.linalg.norm(direct-np.concatenate([dq,W,zn])))
            assert row['sequential_vs_coupled_scalar_difference']<1e-8
        return result,row


def evolve(model,steps,T=.2,diagnostics=False):
    state=model.initial()
    previous=None
    dt=T/steps
    rows=[]
    for j in range(steps):
        pred=state+dt/2*model.rhs(j*dt,state) if previous is None else 1.5*state-.5*previous
        new,row=model.step(j*dt,dt,state,pred,diagnostics=diagnostics)
        previous,state=state,new
        if diagnostics:
            rows.append(row)
    return state,rows


def reference(model,steps,T=.2):
    state=model.initial()
    dt=T/steps
    for j in range(steps):
        t=j*dt
        k1=model.rhs(t,state)
        k2=model.rhs(t+dt/2,state+dt*k1/2)
        k3=model.rhs(t+dt/2,state+dt*k2/2)
        k4=model.rhs(t+dt,state+dt*k3)
        state+=dt*(k1+2*k2+2*k3+k4)/6
    return state


def random_stage_checks():
    rng=np.random.default_rng(20261022)
    model=Complete(.5)
    s=model.space
    rows=[]
    for _ in range(100):
        state=np.concatenate([s.root*rng.uniform(-.2,1.2,s.cells),
            rng.uniform(-.1,.1,s.nv),
            (s.root*rng.uniform(-.15,.15,(2,s.cells))).reshape(-1)])
        dt=10**rng.uniform(-4,1)
        _,r=model.step(0.,dt,state,state)
        assert r['minimum_kappa']>0
        rows.append(r)
    return dict(cases=len(rows),dt_sampling_range=[1e-4,10.],
        minimum_kappa=min(r['minimum_kappa'] for r in rows),
        maximum_balance_residual=max(r['energy_balance_residual'] for r in rows),
        maximum_constraint_residual=max(r['magnetic_constraint_residual'] for r in rows),
        maximum_mass_residual=max(r['phase_mass_residual'] for r in rows),
        maximum_bound_excess=max(r['maximum_phase_increment']-r['rho'] for r in rows),
        maximum_phase_chain_defect=max(r['phase_chain_defect'] for r in rows),
        minimum_response_dissipation=min(r['response_dissipation'] for r in rows),
        minimum_factorization_dissipation=min(r['factorization_dissipation'] for r in rows))


if __name__=='__main__':
    stages=[]
    for amp in [0.,.5]:
        model=Complete(amp)
        state=model.initial()
        for dt in [.01,.2,1.,3.]:
            _,row=model.step(0.,dt,state,state,check_full=True)
            row['field_amplitude']=amp
            assert row['minimum_kappa']>0
            if amp==0.:
                assert row['energy_change']<=1e-10
            stages.append(row)
    noinput=Complete(0.)
    endstate,trajectory=evolve(noinput,128,T=1.,diagnostics=True)
    assert min(r['minimum_kappa'] for r in trajectory)>0
    assert max(r['energy_change'] for r in trajectory)<1e-10
    model=Complete()
    ref=reference(model,4096)
    refdiff=float(np.linalg.norm(ref-reference(model,2048)))
    assert refdiff<1e-9
    temporal=[]
    previous=None
    for steps in [16,32,64,128,256,512]:
        state,_=evolve(model,steps)
        error=float(np.linalg.norm(state-ref))
        row=dict(steps=steps,full_state_error=error)
        if previous is not None:
            row['order']=float(np.log2(previous/error))
        temporal.append(row)
        previous=error
    assert temporal[-1]['order']>1.9
    result=dict(scope='Complete fixed model in energy-compatible bounded-domain quadrature spaces, evolving phase,u,m with original algebraic chemical/magnetic constraints. No spatial-convergence or sparse-efficiency claim.',
                phase_dofs=model.phase_dofs,velocity_dofs=model.space.nv,magnetization_dofs=2*model.space.cells,magnetic_potential_dofs=model.space.npotential,
                stages=stages,random_stage_checks=random_stage_checks(),no_input_trajectory=dict(steps=128,total_time=1.,minimum_kappa=min(r['minimum_kappa'] for r in trajectory),
                    maximum_energy_change=max(r['energy_change'] for r in trajectory),maximum_balance_residual=max(r['energy_balance_residual'] for r in trajectory),
                    maximum_mass_residual=max(r['phase_mass_residual'] for r in trajectory),maximum_magnetic_constraint_residual=max(r['magnetic_constraint_residual'] for r in trajectory),
                    phase_L2_change=float(np.linalg.norm(endstate[:noinput.phase_dofs]-noinput.initial()[:noinput.phase_dofs]))),
                reference_refinement_difference=refdiff,full_model_temporal_convergence=temporal)
    output=Path(__file__).with_name('complete-factorized-checks.json')
    output.write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf-8')
    print(json.dumps({k:v for k,v in result.items() if k!='stages'},indent=2,ensure_ascii=False))
