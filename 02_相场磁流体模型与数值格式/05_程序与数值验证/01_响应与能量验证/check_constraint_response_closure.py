"""Independent diagnostics for reusing a scalar-relaxation constraint closure.

P is used as a convenient gradient projection for explicit examples; the argument
is about kernels of linear constraints, not a periodic-boundary requirement.
"""
from pathlib import Path
import json
import numpy as np


def mode_check(direction, reaction):
    k=np.array(direction,dtype=float)
    P=np.outer(k,k)/(k @ k)
    q=np.array([-k[1],k[0]])/np.linalg.norm(k)
    R=np.array(reaction,dtype=float)
    leak=P @ R @ q
    eigenvalues,eigenvectors=np.linalg.eigh(R)
    dt=1e-6
    evolved=(eigenvectors*np.exp(-dt*eigenvalues)) @ eigenvectors.T @ q
    derivative=P @ (evolved-q)/dt
    residual=float(np.linalg.norm(derivative+leak))
    assert np.linalg.norm(P @ q)<1e-13 and residual<5e-6
    assert np.min(eigenvalues)>0
    return {'wave_direction':direction,'reaction':reaction,
            'initial_constraint_of_q':float(np.linalg.norm(P @ q)),
            'constraint_leakage_norm':float(np.linalg.norm(leak)),
            'finite_time_derivative_residual':residual,
            'kernel_invariance_operator_norm':float(np.linalg.norm(P @ R @ (np.eye(2)-P),2))}


def variable_scalar_check():
    n=32
    x,y=np.meshgrid(2*np.pi*np.arange(n)/n,2*np.pi*np.arange(n)/n)
    kx,ky=np.meshgrid(np.fft.fftfreq(n,d=1/n),np.fft.fftfreq(n,d=1/n))
    denominator=kx*kx+ky*ky
    inverse=np.zeros_like(denominator)
    np.divide(1,denominator,out=inverse,where=denominator>0)
    def project(q):
        dot=kx*np.fft.fft2(q[0])+ky*np.fft.fft2(q[1])
        return np.array([np.fft.ifft2(kx*inverse*dot).real,
                         np.fft.ifft2(ky*inverse*dot).real])
    def rms(q): return float(np.sqrt(np.mean(np.sum(q*q,axis=0))))
    q=np.array([np.cos(y),np.zeros_like(y)])
    gamma=1+.5*np.cos(x)
    initial=rms(project(q))
    leakage=rms(project(gamma*q))
    dt=1e-6
    evolved=np.exp(-dt*gamma)*q
    derivative_residual=rms(project((evolved-q)/dt)+project(gamma*q))
    assert initial<1e-13
    assert abs(leakage/rms(q)-.25)<1e-12
    assert derivative_residual<5e-6
    return {'gamma_min':float(np.min(gamma)),'gamma_max':float(np.max(gamma)),
            'initial_constraint_rms':initial,'constraint_leakage_rms':leakage,
            'leakage_relative_to_input_rms':leakage/rms(q),
            'finite_time_derivative_residual':derivative_residual}


def actual_magnetic_candidate_checks():
    from check_stress_reformulation import StressModel
    from check_transport_magnetostatics import initial_state,applied_field,reaction,local_inverse
    rows=[]
    for n in (5,7,9):
        model=StressModel(n)
        g,p=model.g,model.p
        state=initial_state(g)
        a=state[g.nu_dof:]
        b=applied_field(g,.3,p)-g.p @ a
        rates,_=reaction(g,b,p)
        r11,r12,r22=rates
        R=np.block([[np.diag(r11),np.diag(r12)],[np.diag(r12),np.diag(r22)]])
        leakage=float(np.linalg.norm(g.p @ R @ (np.eye(2*g.cells)-g.p),2))
        F,C,V,_,shift,_=model.operators(a,b,g.v @ state[:g.nu_dof])
        rate=2.
        inverse=local_inverse(g,rate,shift,rates)
        S=(rate+shift)*np.eye(g.nu_dof)+V+F @ inverse @ C
        least=float(np.min(np.linalg.eigvalsh((S+S.T)/2)))
        assert leakage>1e-3 and least>0
        rows.append({'grid':n,'magnetic_relaxation_kernel_leakage_norm':leakage,
                     'candidate_velocity_schur_symmetric_min':least,
                     'scope':'Existing magnetic prototype with two rates, saturation, actual predicted field; frozen-stage check.'})
    return rows


if __name__=='__main__':
    result={'scope':'Necessity test for directly closing a constraint under relaxation; does not exclude alternative reformulations or schemes.',
            'constant_scalar':mode_check([1,1],[[2,0],[0,2]]),
            'constant_anisotropic_generic_mode':mode_check([1,1],[[2,0],[0,1]]),
            'constant_anisotropic_aligned_mode':mode_check([1,0],[[2,0],[0,1]]),
            'spatially_variable_scalar':variable_scalar_check(),
            'actual_magnetic_candidate':actual_magnetic_candidate_checks()}
    assert result['constant_scalar']['constraint_leakage_norm']<1e-13
    assert abs(result['constant_anisotropic_generic_mode']['constraint_leakage_norm']-.5)<1e-13
    assert result['constant_anisotropic_aligned_mode']['constraint_leakage_norm']<1e-13
    Path(__file__).with_name('constraint-response-closure-checks.json').write_text(
        json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(result,ensure_ascii=False,indent=2))
