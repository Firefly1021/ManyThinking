"""Remove coefficient-gradient bounds by a conservative magnetic stress.

Fixed-phase, beta=0 periodic prototype. Amplitude bounds remain conditional.
The reference ODE discretizes this stress form independently of the time scheme.
"""
from pathlib import Path
import json
import numpy as np
from check_transport_magnetostatics import (
    Grid, physical_parameters, applied_field, reaction, local_inverse,
    initial_state)
from response_core import advance_response


class StressModel:
    def __init__(self, n):
        self.g = Grid(n)
        self.p = physical_parameters()

    def operators(self, a, b, w):
        g, p = self.g, self.p
        a1, a2 = a.reshape(2, g.cells)
        b1, b2 = b.reshape(2, g.cells)
        w1, w2 = w.reshape(2, g.cells)
        # div sym(M tensor b): derivatives act on the entire flux.
        d1, d2 = np.diag(b1), np.diag(b2)
        force = np.block([[g.dx @ d1+0.5*g.dy @ d2, 0.5*g.dy @ d1],
                          [0.5*g.dx @ d2, g.dy @ d2+0.5*g.dx @ d1]])
        # The remaining known stress is b tensor b. Its weak norm is used.
        known_force = np.concatenate([g.dx @ (b1*b1)+g.dy @ (b1*b2),
                                      g.dx @ (b1*b2)+g.dy @ (b2*b2)])
        coupling = 0.5*g.diagonal_pair(a2, -a1) @ g.curl @ g.v
        omega = g.curl @ w
        spin = np.block([[np.zeros((g.cells,g.cells)), -np.diag(omega)],
                         [np.diag(omega), np.zeros((g.cells,g.cells))]])
        velocity = g.v.T @ (p['viscosity']*np.kron(np.eye(2),g.lap)+spin) @ g.v
        transport = 0.5*(np.diag(w1) @ g.dx+g.dx @ np.diag(w1)
                         +np.diag(w2) @ g.dy+g.dy @ np.diag(w2))
        av = np.max(np.linalg.norm(a.reshape(2,g.cells),axis=0))
        bv = np.max(np.linalg.norm(b.reshape(2,g.cells),axis=0))
        coefficient = bv+av/np.sqrt(2)
        shift = float(coefficient**2/p['viscosity'])
        return g.v.T @ force, coupling, velocity, transport, shift, g.v.T @ known_force

    def rhs(self, t, z):
        g, p = self.g, self.p
        nv, nc = g.nu_dof, g.cells
        u, m = g.v @ z[:nv], z[nv:]
        u1,u2 = u.reshape(2,nc)
        m1,m2 = m.reshape(2,nc)
        b = applied_field(g,t,p)-g.p @ m
        b1,b2 = b.reshape(2,nc)
        # Direct assembly of the nonlinear stress, separate from operators().
        s11, s22 = m1*b1+b1*b1, m2*b2+b2*b2
        s12 = 0.5*(m1*b2+m2*b1)+b1*b2
        force = np.concatenate([g.dx @ s11+g.dy @ s12,
                                g.dx @ s12+g.dy @ s22])
        omega = g.curl @ u
        convection = np.concatenate([-omega*u2,omega*u1])
        du = g.v.T @ (-p['viscosity']*np.concatenate([g.lap @ u1,g.lap @ u2])
                       -convection+force)
        transport = 0.5*(np.diag(u1) @ g.dx+g.dx @ np.diag(u1)
                         +np.diag(u2) @ g.dy+g.dy @ np.diag(u2))
        (r11,r12,r22), source = reaction(g,b,p)
        rm = np.concatenate([r11*m1+r12*m2,r12*m1+r22*m2])
        rot = 0.5*np.concatenate([omega*m2,-omega*m1])
        dm = -(transport @ m.reshape(2,nc).T).T.reshape(-1)-rot-rm+source
        return np.concatenate([du,dm])

    def reference(self, steps):
        z = initial_state(self.g)
        dt = 1/steps
        for j in range(steps):
            t = j*dt
            k1 = self.rhs(t,z)
            k2 = self.rhs(t+dt/2,z+dt*k1/2)
            k3 = self.rhs(t+dt/2,z+dt*k2/2)
            k4 = self.rhs(t+dt,z+dt*k3)
            z += dt*(k1+2*k2+2*k3+k4)/6
        return z

    def run(self, steps, total_time=1):
        g,p = self.g,self.p
        nv,nc = g.nu_dof,g.cells
        z = initial_state(g)
        previous = None
        pm = g.p @ z[nv:]
        pm_previous = None
        dt = total_time/steps
        out = {'steps':steps,'max_shift':0.,'max_energy_identity_residual':0.,
               'max_weak_energy_inequality_violation':0.,
               'max_global_recurrence_violation':0.,
               'max_constraint_residual':0.,'max_velocity_constraint_residual':0.,
               'max_transport_energy_residual':0.,
               'min_schur_symmetric_eigenvalue':float('inf'),
               'constraint_applications_excluding_initial':0}
        for j in range(steps):
            prediction = z if previous is None else 1.5*z-0.5*previous
            pa = pm if previous is None else 1.5*pm-0.5*pm_previous
            a = prediction[nv:]
            b = applied_field(g,(j+0.5)*dt,p)-pa
            force,coupling,velocity,transport,shift,known_force = self.operators(
                a,b,g.v @ prediction[:nv])
            rates,source = reaction(g,b,p)
            half = np.linalg.solve(np.eye(nc)+dt*transport/4,
                                   np.eye(nc)-dt*transport/4)
            m_in = (half @ z[nv:].reshape(2,nc).T).T.reshape(-1)
            backward = previous is None
            rate = (1 if backward else 2)/dt
            inv = local_inverse(g,rate,shift,rates)
            U,M,uo,mo,schur = advance_response(z[:nv],m_in,prediction[:nv],a,
                velocity,force,coupling,inv,shift,source,dt,backward,
                velocity_source=known_force)
            zin, Z, zout = np.concatenate([z[:nv],m_in]),np.concatenate([U,M]),np.concatenate([uo,mo])
            r11,r12,r22 = rates
            M1,M2 = M.reshape(2,nc)
            RM = np.concatenate([r11*M1+r12*M2,r12*M1+r22*M2])
            az = np.concatenate([velocity @ U-force @ M,coupling @ U+RM])+shift*Z
            work = np.concatenate([known_force,source])+shift*prediction
            increment = 0.5*(zout @ zout-zin @ zin)
            numerical_dissipation = 0.5*np.linalg.norm(zout-zin)**2 if backward else 0.
            residual = abs(increment+numerical_dissipation-dt*((work-az) @ Z))
            nu,rmin = p['viscosity'],min(p['parallel_rate'],p['perpendicular_rate'])
            gradient2 = nu*0.25*(U @ (g.v.T @ np.kron(np.eye(2),g.lap) @ g.v) @ U)
            b2 = np.sum(b.reshape(2,nc)**2,axis=0)
            weak_rhs = dt*(shift*0.5*(prediction @ prediction)+np.sum(b2*b2)/nu
                           +(source @ source)/(2*rmin))
            lhs = increment+numerical_dissipation+dt*(gradient2+rmin*0.5*(M @ M))
            violation = lhs-weak_rhs
            out['max_energy_identity_residual'] = max(out['max_energy_identity_residual'],float(residual))
            out['max_weak_energy_inequality_violation'] = max(out['max_weak_energy_inequality_violation'],float(violation))
            out['max_shift'] = max(out['max_shift'],shift)
            out['min_schur_symmetric_eigenvalue'] = min(out['min_schur_symmetric_eigenvalue'],
                float(np.min(np.linalg.eigvalsh((schur+schur.T)/2))))
            mn = (half @ mo.reshape(2,nc).T).T.reshape(-1)
            zn = np.concatenate([uo,mn])
            # The global recurrence uses only amplitudes and saturation, not gradients.
            B = float(np.sqrt(np.max(b2)))
            en = 0.5*(z @ z)
            emax = max(en,0.5*(previous @ previous) if previous is not None else en)
            ha = applied_field(g,(j+0.5)*dt,p)
            saturation_bound = p['parallel_rate']*p['chi0']*p['saturation_scale']
            C = 4*shift+16*B*B/nu
            D = 2*B*B*(ha @ ha)/nu+nc*saturation_bound**2/(2*rmin)
            recurrence_violation = 0.5*(zn @ zn)-(1+dt*C)*emax-dt*D
            out['max_global_recurrence_violation'] = max(out['max_global_recurrence_violation'],float(recurrence_violation))
            pmn = g.p @ mn
            out['constraint_applications_excluding_initial'] += 1
            hn = applied_field(g,(j+1)*dt,p)-pmn
            out['max_constraint_residual'] = max(out['max_constraint_residual'],float(np.linalg.norm(g.div @ (mn+hn))))
            un = g.v @ uo
            out['max_velocity_constraint_residual'] = max(out['max_velocity_constraint_residual'],
                float(np.linalg.norm(g.div @ un)+np.linalg.norm(np.mean(un.reshape(2,nc),axis=1))))
            out['max_transport_energy_residual'] = max(out['max_transport_energy_residual'],
                float(abs(m_in @ m_in-z[nv:] @ z[nv:])),float(abs(mn @ mn-mo @ mo)))
            previous,z = z,zn
            pm_previous,pm = pm,pmn
        return z,out


def continuum_identity():
    n=32
    x,y=np.meshgrid(2*np.pi*np.arange(n)/n,2*np.pi*np.arange(n)/n)
    kx,ky=np.meshgrid(np.fft.fftfreq(n,d=1/n),np.fft.fftfreq(n,d=1/n))
    k2=kx*kx+ky*ky
    inv=np.zeros_like(k2)
    np.divide(1,k2,out=inv,where=k2>0)
    def dx(f): return np.fft.ifft2(1j*kx*np.fft.fft2(f)).real
    def dy(f): return np.fft.ifft2(1j*ky*np.fft.fft2(f)).real
    m1=0.7+0.1*np.cos(x)+0.2*np.sin(y)
    m2=0.2+0.15*np.sin(x-y)
    dot=kx*np.fft.fft2(m1)+ky*np.fft.fft2(m2)
    b1=0.4-np.fft.ifft2(kx*inv*dot).real
    b2=0.1-np.fft.ifft2(ky*inv*dot).real
    cross=m1*b2-m2*b1
    original=np.array([m1*dx(b1)+m2*dy(b1)+0.5*dy(cross),
                       m1*dx(b2)+m2*dy(b2)-0.5*dx(cross)])
    s11=m1*b1+b1*b1
    s22=m2*b2+b2*b2
    s12=0.5*(m1*b2+m2*b1)+b1*b2
    pressure=0.5*(b1*b1+b2*b2)
    stress=np.array([dx(s11)+dy(s12)-dx(pressure),
                     dx(s12)+dy(s22)-dy(pressure)])
    error=float(np.max(np.abs(original-stress)))
    assert error<1e-12
    return {'max_original_vs_stress_force_error':error}


def frozen_checks():
    rows=[]
    for n in (5,7,9):
        model=StressModel(n)
        g,p=model.g,model.p
        z=initial_state(g)
        a=z[g.nu_dof:]
        b=applied_field(g,0.3,p)-g.p @ a
        f,c,v,t,shift,known=model.operators(a,b,g.v @ z[:g.nu_dof])
        (r11,r12,r22),_=reaction(g,b,p)
        R=np.block([[np.diag(r11),np.diag(r12)],[np.diag(r12),np.diag(r22)]])
        operator=np.block([[v,-f],[c,R]])+shift*np.eye(g.nu_dof+2*g.cells)
        lower=np.block([[0.5*p['viscosity']*(g.v.T @ np.kron(np.eye(2),g.lap) @ g.v),np.zeros_like(f)],
                        [np.zeros_like(c),R]])+0.5*shift*np.eye(len(operator))
        coercivity_min=float(np.min(np.linalg.eigvalsh((operator+operator.T)/2-lower)))
        assert coercivity_min>-1e-10
        # At a fixed diagonal state the two independently assembled spatial RHS agree.
        rhs=model.rhs(0.3,z)[:g.nu_dof]
        diagonal_error=float(np.linalg.norm(rhs-(-v @ z[:g.nu_dof]+f @ a+known)))
        assert diagonal_error<1e-12
        rows.append({'grid':n,'shift':shift,'coercivity_bound_symmetric_min':coercivity_min,
                     'diagonal_consistency_residual':diagonal_error})
    return rows


def high_frequency_checks():
    # a=(sin(kx),cos(kx)), b=(-sin(kx),0): magnetic constraints hold.
    # Total nonisotropic stress has only S12=-sin(kx)cos(kx)/2.
    # Its L2 norm stays bounded while the solenoidal force L2 grows with k.
    rows=[]
    nu=physical_parameters()['viscosity']
    for k in (1,2,4,8,16,32):
        n=8*k+1
        x=2*np.pi*np.arange(n)/n
        a=np.array([np.sin(k*x),np.cos(k*x)])
        b=np.array([-np.sin(k*x),np.zeros(n)])
        # Use the exact continuum supremum, rather than its sampled maximum.
        av,bv=1.,1.
        new=(bv+av/np.sqrt(2))**2/nu
        old=(av+bv)**2/(2*nu)+(0.5*k+k)/2
        stress12=-0.5*np.sin(k*x)*np.cos(k*x)
        force2=-0.5*k*np.cos(2*k*x)
        stress_rms=float(np.sqrt(2*np.mean(stress12**2)))
        force_rms=float(np.sqrt(np.mean(force2**2)))
        # Fourier H^-1 seminorm for the nonzero force mode at frequency 2k.
        force_hminus1=force_rms/(2*k)
        assert new<10 and abs(force_hminus1-1/(4*np.sqrt(2)))<1e-12
        rows.append({'frequency':k,'coefficient_gradient_bound':k,
                     'old_gradient_dependent_shift':float(old),'new_amplitude_only_shift':new,
                     'nonisotropic_stress_rms':stress_rms,'solenoidal_force_L2_rms':force_rms,
                     'solenoidal_force_Hminus1_rms':force_hminus1})
    return rows


def transverse_check():
    model=StressModel(7)
    g,p=model.g,model.p
    m0,h0,rate=0.7,0.5,3.
    a=np.concatenate([np.full(g.cells,m0),np.zeros(g.cells)])
    b=np.concatenate([np.full(g.cells,h0),np.zeros(g.cells)])
    f,c,v,_,_,known=model.operators(a,b,np.zeros(2*g.cells))
    rates,_=reaction(g,b,p)
    inv=local_inverse(g,rate,0,rates)
    schur=rate*np.eye(g.nu_dof)+v+f @ inv @ c
    u=np.concatenate([np.zeros(g.cells),np.sin(g.x)])
    alpha=m0*h0/(4*(rate+p['perpendicular_rate']))
    expected=rate*u+p['viscosity']*np.concatenate([g.lap @ u[:g.cells],g.lap @ u[g.cells:]])
    expected-=alpha*np.concatenate([g.dx @ g.dx @ u[:g.cells],g.dx @ g.dx @ u[g.cells:]])
    residual=float(np.linalg.norm(schur @ (g.v.T @ u)-g.v.T @ expected))
    assert residual<1e-11 and np.linalg.norm(known)<1e-12
    return {'residual':residual,'coupling_diffusion_coefficient':alpha}


def concentration_checks():
    """Fixed quadratic energy does not bound the solenoidal stress force in H^-1.

    p is a periodic gradient and q=Jp is divergence-free. Set m=p+q,h=-p.
    The nonisotropic stress is -sym(q tensor p); it does not vanish in pressure.
    """
    n=257
    x,y=np.meshgrid(2*np.pi*np.arange(n)/n-np.pi,
                    2*np.pi*np.arange(n)/n-np.pi)
    kx,ky=np.meshgrid(np.fft.fftfreq(n,d=1/n),np.fft.fftfreq(n,d=1/n))
    k2=kx*kx+ky*ky
    inv=np.zeros_like(k2)
    np.divide(1,k2,out=inv,where=k2>0)
    area=(2*np.pi)**2
    rows=[]
    for epsilon in (0.5,0.25,0.125):
        phi=np.zeros((n,n))
        for ix in (-1,0,1):
            for iy in (-1,0,1):
                phi+=np.exp(-((x+2*np.pi*ix)**2+(y+2*np.pi*iy)**2)/(2*epsilon**2))
        phat=np.fft.fft2(phi)
        px=np.fft.ifft2(1j*kx*phat).real
        py=np.fft.ifft2(1j*ky*phat).real
        factor=np.sqrt(area*np.mean(3*(px*px+py*py)))
        px,py=px/factor,py/factor
        qx,qy=-py,px
        m1,m2=px+qx,py+qy
        h1,h2=-px,-py
        stress11=-qx*px
        stress22=-qy*py
        stress12=-0.5*(qx*py+qy*px)
        f1=1j*(kx*np.fft.fft2(stress11)+ky*np.fft.fft2(stress12))
        f2=1j*(kx*np.fft.fft2(stress12)+ky*np.fft.fft2(stress22))
        dot=kx*f1+ky*f2
        f1,f2=f1-kx*inv*dot,f2-ky*inv*dot
        hminus1=float(np.sqrt(area*np.sum((np.abs(f1)**2+np.abs(f2)**2)*inv)/n**4))
        energy=float(area*np.mean(m1*m1+m2*m2+h1*h1+h2*h2))
        constraint=float(np.max(np.abs(np.fft.ifft2(1j*(kx*np.fft.fft2(m1+h1)+ky*np.fft.fft2(m2+h2))).real)))
        assert abs(energy-1)<1e-12 and constraint<1e-11
        rows.append({'concentration_width':epsilon,'quadratic_norm_squared':energy,
                     'solenoidal_force_Hminus1_norm':hminus1,
                     'magnetization_Linfinity':float(np.max(np.hypot(m1,m2))),
                     'field_Linfinity':float(np.max(np.hypot(h1,h2))),
                     'divergence_constraint_residual':constraint})
    assert rows[-1]['solenoidal_force_Hminus1_norm']/rows[0]['solenoidal_force_Hminus1_norm']>3.9
    return rows


if __name__=='__main__':
    model=StressModel(5)
    reference=model.reference(4096)
    difference=float(np.linalg.norm(reference-model.reference(2048))/np.sqrt(model.g.cells))
    assert difference<1e-9
    temporal=[]
    for steps in (16,32,64,128):
        z,row=model.run(steps)
        row['rms_error_against_independent_RK4']=float(np.linalg.norm(z-reference)/np.sqrt(model.g.cells))
        if temporal:
            row['observed_order']=float(np.log2(temporal[-1]['rms_error_against_independent_RK4']/row['rms_error_against_independent_RK4']))
        temporal.append(row)
    assert temporal[-1]['observed_order']>1.85
    large=[]
    for tau in (0.5,1.,3.):
        _,row=model.run(4,total_time=4*tau)
        row['tau']=tau
        large.append(row)
    for row in temporal+large:
        assert row['min_schur_symmetric_eigenvalue']>0
        assert row['max_energy_identity_residual']<1e-10
        assert row['max_weak_energy_inequality_violation']<1e-10
        assert row['max_global_recurrence_violation']<1e-10
        assert row['max_constraint_residual']<1e-10
        assert row['max_velocity_constraint_residual']<1e-10
        assert row['max_transport_energy_residual']<1e-10
        assert row['constraint_applications_excluding_initial']==row['steps']
    result={'scope':'2D periodic, fixed phase, beta=0. No coefficient gradients in stability bound; uniform amplitudes remain a hypothesis.',
            'continuum_identity':continuum_identity(),'frozen_coercivity':frozen_checks(),
            'transverse_local_response_check':transverse_check(),
            'high_frequency_checks':high_frequency_checks(),
            'fixed_energy_concentration_negative_checks':concentration_checks(),
            'RK4_2048_vs_4096_rms_difference':difference,
            'temporal_convergence':temporal,'large_step_checks':large}
    Path(__file__).with_name('stress-reformulation-checks.json').write_text(
        json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(result,ensure_ascii=False,indent=2))
