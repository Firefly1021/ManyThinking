"""Transfer the identical response core to corotational Maxwell stress.

Stress is an original symmetric physical tensor, not an auxiliary variable or
a conformation tensor with a positive-definiteness constraint.
"""
from pathlib import Path
import json
import numpy as np
from check_transport_magnetostatics import Grid
from response_core import advance_response


class Maxwell:
    def __init__(self,n=5):
        self.grid=Grid(n)
        g=self.grid
        z=np.zeros_like(g.dx)
        rt=np.sqrt(2)
        # Coordinates q=(sigma_11, sigma_22, sqrt(2)*sigma_12)
        # make the Euclidean norm equal to the tensor Frobenius norm.
        self.strain=np.block([[g.dx,z],[z,g.dy],[g.dy/rt,g.dx/rt]])
        self.force=np.block([[g.dx,z,g.dy/rt],[z,g.dy,g.dx/rt]])
        self.strain_v=self.strain @ g.v
        self.force_v=g.v.T @ self.force
        self.viscosity=0.8
        self.polymer_viscosity=0.2
        self.relaxation=0.7
        self.lap_v=g.v.T @ np.kron(np.eye(2),g.lap) @ g.v

    def initial(self):
        g=self.grid
        psi=0.04*np.sin(g.x)*np.sin(g.y)
        u=np.concatenate([g.dy @ psi,-g.dx @ psi])
        q=np.concatenate([0.06+0.01*np.cos(g.x),-0.03+0.02*np.sin(g.y),
                          0.01*np.cos(g.x-g.y)])
        return np.concatenate([g.v.T @ u,q])

    def transport(self,w):
        g=self.grid
        w1,w2=w.reshape(2,g.cells)
        return 0.5*(np.diag(w1) @ g.dx+g.dx @ np.diag(w1)
                    +np.diag(w2) @ g.dy+g.dy @ np.diag(w2))

    def coupling(self,a):
        g=self.grid
        a1,a2,a3=a.reshape(3,g.cells)
        commutator=np.vstack([np.diag(a3/np.sqrt(2)),np.diag(-a3/np.sqrt(2)),
                               np.diag((a2-a1)/np.sqrt(2))]) @ g.curl @ g.v
        return commutator-2*self.polymer_viscosity*self.strain_v

    def rhs(self,state):
        g=self.grid
        nv,nc=g.nu_dof,g.cells
        uc,q=state[:nv],state[nv:]
        u=g.v @ uc
        u1,u2=u.reshape(2,nc)
        omega=g.curl @ u
        convection=np.concatenate([-omega*u2,omega*u1])
        du=-self.viscosity*self.lap_v @ uc-g.v.T @ convection+self.force_v @ q
        t=self.transport(u)
        dq=-(t @ q.reshape(3,nc).T).T.reshape(-1)-self.coupling(q) @ uc-self.relaxation*q
        return np.concatenate([du,dq])

    def rk4(self,state,dt):
        k1=self.rhs(state)
        k2=self.rhs(state+dt*k1/2)
        k3=self.rhs(state+dt*k2/2)
        k4=self.rhs(state+dt*k3)
        return state+dt*(k1+2*k2+2*k3+k4)/6

    def run(self,steps):
        g=self.grid
        nv,nc=g.nu_dof,g.cells
        dt=1/steps
        state=self.initial()
        previous=None
        max_balance=0.0
        max_transport=0.0
        max_gain_violation=0.0
        min_shifted=float("inf")
        min_velocity=float("inf")
        max_shift=0.0
        for _ in range(steps):
            pred=state if previous is None else 1.5*state-0.5*previous
            w=g.v @ pred[:nv]
            a=pred[nv:]
            stress_bound=float(np.max(np.sqrt(np.sum(a.reshape(3,nc)**2,axis=0))))
            c1=1+2*self.polymer_viscosity+2*stress_bound
            shift=c1*c1/(2*self.viscosity)
            max_shift=max(max_shift,shift)
            t=self.transport(w)
            transport_map=np.linalg.solve(np.eye(nc)+dt*t/4,np.eye(nc)-dt*t/4)
            q_in=(transport_map @ state[nv:].reshape(3,nc).T).T.reshape(-1)
            max_transport=max(max_transport,abs(q_in @ q_in-state[nv:] @ state[nv:]))
            omega=g.curl @ w
            spin=np.block([[np.zeros((nc,nc)),-np.diag(omega)],
                           [np.diag(omega),np.zeros((nc,nc))]])
            velocity=self.viscosity*self.lap_v+g.v.T @ spin @ g.v
            coupling=self.coupling(a)
            backward=previous is None
            rate=(1 if backward else 2)/dt
            inverse=np.eye(3*nc)/(rate+shift+self.relaxation)
            us,qs,uo,qo,schur=advance_response(state[:nv],q_in,pred[:nv],a,
                velocity,self.force_v,coupling,inverse,shift,np.zeros(3*nc),dt,backward)
            min_velocity=min(min_velocity,float(np.min(np.linalg.eigvalsh((schur+schur.T)/2))))
            a0=np.block([[velocity,-self.force_v],
                         [coupling,self.relaxation*np.eye(3*nc)]])
            if previous is None:
                shifted=a0+shift*np.eye(nv+3*nc)
                min_shifted=float(np.min(np.linalg.eigvalsh((shifted+shifted.T)/2)))
                assert min_shifted >= -1e-10
            middle=np.concatenate([us,qs])
            input_stage=np.concatenate([state[:nv],q_in])
            out_stage=np.concatenate([uo,qo])
            if not backward:
                delta=0.5*(out_stage @ out_stage-input_stage @ input_stage)
                work=dt*(shift*pred @ middle-middle @ (a0+shift*np.eye(len(middle))) @ middle)
                max_balance=max(max_balance,abs(delta-work))
            max_gain_violation=max(max_gain_violation,float(np.linalg.norm(out_stage)-np.linalg.norm(input_stage)-dt*shift*np.linalg.norm(pred)))
            q_new=(transport_map @ qo.reshape(3,nc).T).T.reshape(-1)
            previous,state=state,np.concatenate([uo,q_new])
        assert max_balance < 1e-10
        assert max_transport < 1e-10
        assert max_gain_violation < 1e-10
        assert min_velocity > 0
        return state,{"steps":steps,"max_shift":max_shift,
                       "initial_shifted_operator_symmetric_min":min_shifted,
                       "min_velocity_symmetric_eigenvalue":min_velocity,
                       "max_energy_identity_residual":max_balance,
                       "max_transport_norm_residual":max_transport,
                       "max_stage_norm_bound_violation":max_gain_violation}


if __name__ == "__main__":
    problem=Maxwell()
    reference=problem.initial()
    for _ in range(4096):
        reference=problem.rk4(reference,1/4096)
    rows=[]
    for steps in (16,32,64,128):
        final,row=problem.run(steps)
        row["rms_error_against_fine_RK4"]=float(np.linalg.norm(final-reference)/np.sqrt(problem.grid.cells))
        if rows:
            row["observed_order"]=float(np.log2(rows[-1]["rms_error_against_fine_RK4"]/row["rms_error_against_fine_RK4"]))
        rows.append(row)
    assert rows[-1]["observed_order"] > 1.85
    output={"model":"Corotational Maxwell stress, periodic 2D, original symmetric tensor with three independent components.",
            "shared_solver":"response_core.advance_response, identical to magnetic prototype",
            "scope":"Fixed-grid temporal test and conditional frozen-coefficient stability; no full PDE convergence or novelty claim.",
            "temporal_convergence":rows}
    Path(__file__).with_name("tensor-response-checks.json").write_text(json.dumps(output,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(output,ensure_ascii=False,indent=2))
