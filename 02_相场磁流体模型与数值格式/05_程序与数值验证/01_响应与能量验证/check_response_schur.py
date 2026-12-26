"""Original-endpoint response rearrangement of the velocity/magnetic core.

No capillary/phase evolution in these PDE-space checks. Scalar source tests
and a pressure-projection diagnostic are clearly separated below.
"""
from pathlib import Path
import json
import numpy as np
from check_original_energy_core import Core, integrate, reference
from check_continuous_reformulation import coefficients,local_apply


class ResponseCore(Core):
    def step(self,t,dt,state,prediction,phase=None,diagnostics=True,check_full=False):
        s=self.space
        p=s.params
        nv=s.nv
        u0,m0=state[:nv],state[nv:]
        G=s.gradient_basis
        phi0=-G.T@m0
        ha0,han=self.background(t),self.background(t+dt)
        havg=(ha0+han)/2
        h0=ha0+G@phi0
        phase=np.ones(s.cells) if phase is None else phase
        a=prediction[nv:].reshape(2,s.cells)/s.root
        b=(self.background(t+dt/2)-self.project(prediction[nv:])).reshape(2,s.cells)/s.root
        ell,ja,tensor=coefficients(a,b,phase,p,self.beta)
        B=self.coupling(prediction[nv:])
        av=p['viscosity']*s.stiffness+np.einsum('j,jil->il',prediction[:nv],s.velocity_spins)
        alpha=dt/2
        A=np.eye(nv)+alpha*av
        # First RHS using the original fluid operator. This response is work
        # storage, not an independently evolved velocity or an extra ODE.
        y=np.linalg.solve(A,u0)
        cross=B.T@G
        potential=(1+alpha*p['perpendicular_rate'])*np.eye(s.npotential)
        potential+=alpha*G.T@local_apply(tensor,G)+alpha*alpha*self.mu*cross.T@cross
        rhs=phi0+alpha*G.T@B@y-alpha*G.T@local_apply(tensor,havg)
        rhs-=alpha*alpha*self.mu*cross.T@(B.T@havg)
        phim=np.linalg.solve(potential,rhs)
        phin=2*phim-phi0
        H=havg+G@phim
        F=B.T@H
        # Second RHS, same A. There is no A^{-1} action inside potential.
        U=np.linalg.solve(A,u0-alpha*self.mu*F)
        un=2*U-u0
        mn=((1-alpha*p['perpendicular_rate'])*m0+
            dt*(local_apply(tensor,H)-B@y+alpha*self.mu*B@F))/(1+alpha*p['perpendicular_rate'])
        out=np.concatenate([un,mn])
        if not diagnostics:
            return out,{}
        hn=han+G@phin
        change=.5*(un@un-u0@u0+self.mu*(hn@hn-h0@h0))
        visc=p['viscosity']*(U@s.stiffness@U)
        mag=np.tile(p['perpendicular_rate']+ell,2)*H@H+self.beta*(H@local_apply(ja,H))
        external=self.mu*((han-ha0+dt*p['perpendicular_rate']*havg)@H)
        extra=dt*self.mu*(F@(alpha*self.mu*F-y+U))
        residual=change+dt*(visc+self.mu*mag)+extra-external
        row=dict(dt=dt,minimum_kappa=float(np.min(p['perpendicular_rate']+ell)),
            endpoint_constraint_residual=float(np.linalg.norm(phin+G.T@mn)),
            energy_change=float(change),extra_response_dissipation=float(extra),
            energy_balance_residual=float(residual),external_work=float(external),
            fluid_rhs_solves=2,potential_solves=1,
            reaction_correction_norm=float(np.linalg.norm(B@(alpha*self.mu*F-y+U))))
        assert abs(residual)<1e-10
        assert row['endpoint_constraint_residual']<1e-10
        assert extra>-1e-12
        if check_full:
            Ainv=np.linalg.solve(A,np.eye(nv))
            correction=B@(np.eye(nv)-Ainv)@B.T
            D=(1+alpha*p['perpendicular_rate'])*np.eye(s.npotential)
            D+=alpha*G.T@local_apply(tensor,G)+alpha*alpha*self.mu*G.T@correction@G
            full=np.block([[A,alpha*self.mu*cross],[-alpha*cross.T,D]])
            frhs=np.concatenate([u0-alpha*self.mu*B.T@havg,
                phi0-alpha*G.T@local_apply(tensor,havg)-alpha*alpha*self.mu*G.T@correction@havg])
            direct=np.linalg.solve(full,frhs)
            row['response_vs_endpoint_system_difference']=float(np.linalg.norm(direct-np.concatenate([U,phim])))
            assert row['response_vs_endpoint_system_difference']<1e-10
        return out,row


def general_matrix_lemma():
    rng=np.random.default_rng(20261022)
    mineig=1e99
    maxnorm=0.
    for _ in range(200):
        n=7
        d=rng.normal(size=(n,n))
        d=d.T@d
        k=rng.normal(size=(n,n))
        k=3*(k-k.T)
        alpha=10**rng.uniform(-5,2)
        A=np.eye(n)+alpha*(d+k)
        inv=np.linalg.solve(A,np.eye(n))
        T=np.eye(n)-(inv+inv.T)/2
        mineig=min(mineig,float(np.linalg.eigvalsh(T)[0]))
        maxnorm=max(maxnorm,float(np.linalg.norm(inv,2)))
    assert mineig>-1e-12 and maxnorm<1+1e-12
    return dict(cases=200,minimum_symmetric_response_eigenvalue=mineig,maximum_inverse_norm=maxnorm)


def projection_order_probe():
    # Divergence-free velocity has one mode. The eliminated ambient force has
    # an additional gradient component gamma that the pressure would remove.
    # Replacing the projected force norm by its full ambient norm adds O(tau)
    # physical damping, despite its nonnegative energy sign.
    initial=np.array([.7,.4])
    T=1.
    exact=np.array([[np.cos(T),-np.sin(T)],[np.sin(T),np.cos(T)]])@initial
    rows=[]
    prev=[None,None]
    for steps in [8,16,32,64,128,256]:
        dt=T/steps
        alpha=dt/2
        errors=[]
        for gamma in [0.,1.]:
            u,h=initial
            for _ in range(steps):
                H=(h+alpha*u)/(1+alpha*alpha*(1+gamma*gamma))
                U=u-alpha*H
                u,h=2*U-u,2*H-h
            errors.append(float(np.linalg.norm(np.array([u,h])-exact)))
        row=dict(steps=steps,projected_error=errors[0],unprojected_error=errors[1])
        if prev[0] is not None:
            row.update(projected_order=float(np.log2(prev[0]/errors[0])),unprojected_order=float(np.log2(prev[1]/errors[1])))
        rows.append(row)
        prev=errors
    assert rows[-1]['projected_order']>1.98
    assert .95<rows[-1]['unprojected_order']<1.05
    return rows


def full_phase_balance():
    from check_phase_majorization import step,F,f,fp,neumann_graph
    rng=np.random.default_rng(73)
    nq,nu,nh,nphi=7,4,6,3
    dt,eps,M,lam,mu,rp,beta=.17,.2,.4,1.2,.8,1.1,.35
    alpha=dt/2
    P=np.eye(nq)-np.ones((nq,nq))/nq
    K=neumann_graph(nq)
    q=rng.uniform(.1,.9,nq)
    u=rng.normal(size=nu)
    w=u+.1*rng.normal(size=nu)
    T=P@rng.normal(size=(nq,nu))
    qn,info=step(q,dt,K,T@w,eps=eps,mobility=M,lam=lam)
    d=qn-q
    W=lam*(eps*K@(q+d/2)+(f(q)+(fp(q)/2+info['S'])*d)/eps)
    m=rng.normal(size=nh)
    G,_=np.linalg.qr(rng.normal(size=(nh,nphi)))
    ha0,han=rng.normal(size=(2,nphi))@G.T
    phi0=-G.T@m
    h0=ha0+G@phi0
    haavg=(ha0+han)/2
    B=rng.normal(size=(nh,nu))
    z=rng.normal(size=(nu,nu))
    visc=z.T@z
    z=rng.normal(size=(nu,nu))
    Av=visc+z-z.T
    A=np.eye(nu)+alpha*Av
    L=.6*np.eye(nh)
    a=rng.normal(size=nh)
    for j in range(0,nh,3):
        aj=a[j:j+3]
        L[j:j+3,j:j+3]+=beta*(np.dot(aj,aj)*np.eye(3)-np.outer(aj,aj))
    rhs=u+alpha*T.T@W
    y=np.linalg.solve(A,rhs)
    cross=B.T@G
    S=(1+alpha*rp)*np.eye(nphi)+alpha*G.T@L@G+alpha*alpha*mu*cross.T@cross
    rhsphi=phi0+alpha*G.T@B@y-alpha*G.T@L@haavg-alpha*alpha*mu*cross.T@B.T@haavg
    phim=np.linalg.solve(S,rhsphi)
    H=haavg+G@phim
    force=B.T@H
    U=np.linalg.solve(A,rhs-alpha*mu*force)
    un=2*U-u
    phin=2*phim-phi0
    hn=han+G@phin
    mn=((1-alpha*rp)*m+dt*(L@H-B@y+alpha*mu*B@force))/(1+alpha*rp)
    def energy(q,u,h):
        return lam*(eps*q@K@q/2+np.sum(F(q))/eps)+u@u/2+mu*h@h/2
    RF=lam/eps*np.sum(F(qn)-F(q)-(f(q)+(fp(q)/2+info['S'])*d)*d)
    diss=M*np.linalg.norm(P@W)**2+U@visc@U+mu*H@(rp*np.eye(nh)+L)@H
    extra=dt*mu*force@(alpha*mu*force-y+U)
    external=mu*(han-ha0+dt*rp*haavg)@H
    caplag=dt*(w-U)@(-T.T@W)
    residual=energy(qn,un,hn)-energy(q,u,h0)+dt*diss+extra-external-RF-caplag
    assert abs(residual)<1e-10
    assert RF<=0 and extra>=-1e-12
    return dict(energy_balance_residual=float(abs(residual)),
        mass_residual=float(abs(qn.sum()-q.sum())),
        magnetic_constraint_residual=float(np.linalg.norm(phin+G.T@mn)),
        phase_chain_defect=float(RF),extra_magnetic_response_dissipation=float(extra),
        remaining_capillary_lag_work=float(caplag),
        note='Full finite-dimensional phase+magnetic+flow balance, not a full PDE stability theorem.')


if __name__=='__main__':
    stage=[]
    for amplitude in [0.,.5]:
        model=ResponseCore(amplitude)
        state=model.space.initial()
        for dt in [.01,.2,1.,3.]:
            _,row=model.step(0.,dt,state,state,phase=.65+.15*np.cos(2*np.pi*model.space.x),check_full=True)
            row['field_amplitude']=amplitude
            assert row['minimum_kappa']>0
            if amplitude==0:
                assert row['energy_change']<1e-12
            stage.append(row)
    model=ResponseCore(0.)
    _,trajectory=integrate(model,64,total=1.,diagnostics=True)
    assert max(r['energy_change'] for r in trajectory)<1e-12
    model=ResponseCore()
    ref=reference(model,2048)
    refdiff=float(np.linalg.norm(ref-reference(model,1024)))
    temporal=[]
    previous=None
    for steps in [8,16,32,64,128]:
        state,_=integrate(model,steps)
        error=float(np.linalg.norm(state-ref))
        row=dict(steps=steps,state_error=error)
        if previous is not None:
            row['order']=float(np.log2(previous/error))
        temporal.append(row)
        previous=error
    assert temporal[-1]['order']>1.9
    result=dict(scope='Original kinetic+field energy and original magnetic constraint, two-rate saturation and beta. Phase is fixed; full phase/capillary energy still open.',
        stage=stage,general_matrix_lemma=general_matrix_lemma(),
        no_input_trajectory=dict(steps=64,minimum_kappa=min(r['minimum_kappa'] for r in trajectory),maximum_energy_change=max(r['energy_change'] for r in trajectory),max_balance_residual=max(abs(r['energy_balance_residual']) for r in trajectory)),
        fixed_phase_temporal_convergence=temporal,reference_refinement_difference=refdiff,
        dropping_pressure_projection_probe=projection_order_probe(),
        full_phase_balance=full_phase_balance())
    output=Path(__file__).with_name('response-schur-checks.json')
    output.write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf-8')
    print(output.read_text(encoding='utf-8'))
