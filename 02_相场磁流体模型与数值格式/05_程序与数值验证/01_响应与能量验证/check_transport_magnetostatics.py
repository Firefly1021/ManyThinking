"""Periodic 2-D prototype: transport, rotation, double relaxation, saturation.

No phase evolution and beta=0. Spatially discretizes the rewritten force,
not a claim of exact equivalence to a separately discretized original force.
"""
from pathlib import Path
import json
import numpy as np
from response_core import advance_response


class Grid:
    def __init__(self, n):
        self.n = n
        self.cells = n*n
        h = 2*np.pi/n
        self.h = h
        eye = np.eye(n)
        plus = np.roll(eye, 1, axis=1)
        d = (plus-plus.T)/(2*h)
        lap = (2*eye-plus-plus.T)/(h*h)
        self.dx = np.kron(eye, d)
        self.dy = np.kron(d, eye)
        self.lap = np.kron(eye, lap)+np.kron(lap, eye)
        self.div = np.hstack([self.dx, self.dy])
        self.curl = np.hstack([-self.dy, self.dx])
        gradient = -self.div.T
        # Orthogonal projection onto the discrete gradient space.
        self.p = gradient @ np.linalg.pinv(gradient, rcond=1e-12)
        self.p = 0.5*(self.p+self.p.T)
        means = np.block([[np.ones((1,self.cells))/self.cells, np.zeros((1,self.cells))],
                          [np.zeros((1,self.cells)), np.ones((1,self.cells))/self.cells]])
        constraints = np.vstack([self.div, means])
        _, singular, vh = np.linalg.svd(constraints, full_matrices=True)
        rank = int(np.sum(singular > 1e-11))
        self.v = vh[rank:].T  # Divergence-free, zero-mean velocity basis.
        self.nu_dof = self.v.shape[1]
        x, y = np.meshgrid(2*np.pi*np.arange(n)/n, 2*np.pi*np.arange(n)/n)
        self.x, self.y = x.ravel(), y.ravel()

    def diagonal_pair(self, first, second):
        return np.vstack([np.diag(first), np.diag(second)])

    def field_bounds(self, field):
        a = field.reshape(2, self.n, self.n)
        value = float(np.max(np.sqrt(np.sum(a*a, axis=0))))
        gx = float(np.max(np.sqrt(np.sum(((np.roll(a, -1, axis=2)-a)/self.h)**2, axis=0))))
        gy = float(np.max(np.sqrt(np.sum(((np.roll(a, -1, axis=1)-a)/self.h)**2, axis=0))))
        return value, float(np.sqrt(gx*gx+gy*gy))


def physical_parameters():
    return {"viscosity": 0.3, "parallel_rate": 1.1, "perpendicular_rate": 1.7,
            "regularization": 0.2, "chi0": 0.4, "saturation_scale": 1.0,
            "field_amplitude": 0.5, "field_frequency": 1.2}


def applied_field(grid, t, params):
    h = params["field_amplitude"]
    omega = params["field_frequency"]
    return np.concatenate([np.full(grid.cells, h*np.cos(omega*t)),
                           np.full(grid.cells, h*np.sin(omega*t))])


def reaction(grid, b, params):
    b1, b2 = b.reshape(2, grid.cells)
    delta = params["regularization"]
    radius2 = b1*b1+b2*b2+delta*delta
    apar, aperp = params["parallel_rate"], params["perpendicular_rate"]
    r11 = aperp+(apar-aperp)*b1*b1/radius2
    r22 = aperp+(apar-aperp)*b2*b2/radius2
    r12 = (apar-aperp)*b1*b2/radius2
    susceptibility = params["chi0"]/(1+np.sqrt(radius2)/params["saturation_scale"])
    source = apar*np.tile(susceptibility, 2)*b
    return (r11, r12, r22), source


def local_inverse(grid, r, shift, rates):
    r11, r12, r22 = rates
    aa, dd = r+shift+r11, r+shift+r22
    determinant = aa*dd-r12*r12
    return np.block([[np.diag(dd/determinant), np.diag(-r12/determinant)],
                     [np.diag(-r12/determinant), np.diag(aa/determinant)]])


def matrices(grid, a, b, w, params):
    a1, a2 = a.reshape(2, grid.cells)
    b1, b2 = b.reshape(2, grid.cells)
    w1, w2 = w.reshape(2, grid.cells)
    # Rewritten full magnetic force: 1/2 [(curl M) x b - (a+b) div M].
    force = 0.5*(grid.diagonal_pair(-b2, b1) @ grid.curl
                 -grid.diagonal_pair(a1+b1, a2+b2) @ grid.div)
    rotation = 0.5*grid.diagonal_pair(a2, -a1) @ grid.curl
    omega = grid.curl @ w
    spin = np.block([[np.zeros((grid.cells, grid.cells)), -np.diag(omega)],
                     [np.diag(omega), np.zeros((grid.cells, grid.cells))]])
    visc = params["viscosity"]
    velocity = grid.v.T @ (visc*np.kron(np.eye(2), grid.lap)+spin) @ grid.v
    transport = 0.5*(np.diag(w1) @ grid.dx+grid.dx @ np.diag(w1)
                     +np.diag(w2) @ grid.dy+grid.dy @ np.diag(w2))
    av, ag = grid.field_bounds(a)
    bv, bg = grid.field_bounds(b)
    c1, c0 = av+bv, 0.5*ag+bg
    shift = c1*c1/(2*visc)+c0/2
    return grid.v.T @ force, rotation @ grid.v, velocity, transport, shift


def rhs(grid, t, state, params):
    nv, nc = grid.nu_dof, grid.cells
    velocity = grid.v @ state[:nv]
    magnetization = state[nv:]
    u1, u2 = velocity.reshape(2, nc)
    m1, m2 = magnetization.reshape(2, nc)
    field = applied_field(grid, t, params)-grid.p @ magnetization
    h1, h2 = field.reshape(2, nc)
    curl_u = grid.curl @ velocity
    curl_m = grid.curl @ magnetization
    div_m = grid.div @ magnetization
    force = 0.5*np.concatenate([-curl_m*h2-(m1+h1)*div_m,
                                curl_m*h1-(m2+h2)*div_m])
    adv_u = np.concatenate([-curl_u*u2, curl_u*u1])
    du = grid.v.T @ (-params["viscosity"]*np.concatenate([grid.lap @ u1, grid.lap @ u2])-adv_u+force)
    transport = 0.5*(np.diag(u1) @ grid.dx+grid.dx @ np.diag(u1)
                     +np.diag(u2) @ grid.dy+grid.dy @ np.diag(u2))
    (r11, r12, r22), source = reaction(grid, field, params)
    rm = np.concatenate([r11*m1+r12*m2, r12*m1+r22*m2])
    rot = 0.5*np.concatenate([curl_u*m2, -curl_u*m1])
    dm = -np.concatenate([transport @ m1, transport @ m2])-rot-rm+source
    return np.concatenate([du, dm])


def rk4_step(grid, t, state, dt, params):
    k1 = rhs(grid, t, state, params)
    k2 = rhs(grid, t+dt/2, state+dt*k1/2, params)
    k3 = rhs(grid, t+dt/2, state+dt*k2/2, params)
    k4 = rhs(grid, t+dt, state+dt*k3, params)
    return state+dt*(k1+2*k2+2*k3+k4)/6


def initial_state(grid):
    psi = 0.04*np.sin(grid.x)*np.sin(grid.y)
    velocity = np.concatenate([grid.dy @ psi, -grid.dx @ psi])
    m = np.concatenate([0.16+0.03*np.cos(grid.x)+0.02*np.sin(grid.y),
                        0.05+0.02*np.cos(grid.x-grid.y)])
    return np.concatenate([grid.v.T @ velocity, m])


def run_scheme(grid, steps, params, total_time=1.0):
    dt = total_time/steps
    nv, nc = grid.nu_dof, grid.cells
    state = initial_state(grid)
    previous = None
    pm_current = grid.p @ state[nv:]
    pm_previous = None
    max_shift = 0.0
    min_velocity_symmetric_eigenvalue = float("inf")
    max_constraint_residual = 0.0
    max_velocity_constraint_residual = 0.0
    max_step_energy_residual = 0.0
    max_transport_energy_residual = 0.0
    max_stage_gain_violation = 0.0
    reference_constraint_calls = 0

    for step in range(steps):
        predicted = state if previous is None else 1.5*state-0.5*previous
        predicted_pm = pm_current if previous is None else 1.5*pm_current-0.5*pm_previous
        a = predicted[nv:]
        w = grid.v @ predicted[:nv]
        b = applied_field(grid, (step+0.5)*dt, params)-predicted_pm
        force, rotation, vel, transport, shift = matrices(grid, a, b, w, params)
        max_shift = max(max_shift, shift)
        rates, source = reaction(grid, b, params)
        half_map = np.linalg.solve(np.eye(nc)+dt*transport/4, np.eye(nc)-dt*transport/4)
        m_in = (half_map @ state[nv:].reshape(2, nc).T).T.reshape(-1)
        max_transport_energy_residual = max(max_transport_energy_residual,
            abs(np.dot(m_in,m_in)-np.dot(state[nv:],state[nv:])))

        backward_euler = previous is None
        rate = (1 if backward_euler else 2)/dt
        qinverse = local_inverse(grid, rate, shift, rates)
        # Only local derivative/coefficient operators enter this velocity matrix.
        # The magnetostatic projection is absent from the solve.
        u_stage, m_stage, u_out, m_out, schur = advance_response(
            state[:nv], m_in, predicted[:nv], predicted[nv:],
            vel, force, rotation, qinverse, shift, source, dt, backward_euler)
        min_velocity_symmetric_eigenvalue = min(min_velocity_symmetric_eigenvalue,
            float(np.min(np.linalg.eigvalsh(0.5*(schur+schur.T)))))

        input_stage = np.concatenate([state[:nv], m_in])
        middle = np.concatenate([u_stage, m_stage])
        output_stage = np.concatenate([u_out,m_out])
        if backward_euler:
            pass
        else:
            r11, r12, r22 = rates
            m1, m2 = m_stage.reshape(2, nc)
            reaction_m = np.concatenate([r11*m1+r12*m2, r12*m1+r22*m2])
            a0_stage = np.concatenate([vel @ u_stage-force @ m_stage,
                                       rotation @ u_stage+reaction_m])
            energy_increment = 0.5*(output_stage @ output_stage-input_stage @ input_stage)
            expected_work = dt*((shift*predicted+np.concatenate([np.zeros(nv),source])) @ middle
                                -(a0_stage+shift*middle) @ middle)
            max_step_energy_residual = max(max_step_energy_residual, abs(energy_increment-expected_work))
        gain_rhs = np.linalg.norm(input_stage)+dt*np.linalg.norm(shift*predicted+np.concatenate([np.zeros(nv),source]))
        max_stage_gain_violation = max(max_stage_gain_violation, float(np.linalg.norm(output_stage)-gain_rhs))

        m_new = (half_map @ output_stage[nv:].reshape(2, nc).T).T.reshape(-1)
        new_state = np.concatenate([output_stage[:nv], m_new])
        velocity_new = grid.v @ new_state[:nv]
        velocity_residual = np.linalg.norm(grid.div @ velocity_new)+np.linalg.norm(np.mean(velocity_new.reshape(2,nc),axis=1))
        max_velocity_constraint_residual = max(max_velocity_constraint_residual, float(velocity_residual))
        max_transport_energy_residual = max(max_transport_energy_residual,
            abs(np.dot(m_new,m_new)-np.dot(output_stage[nv:],output_stage[nv:])))
        # The single new magnetic-constraint solve at this time step.
        new_pm = grid.p @ m_new
        reference_constraint_calls += 1
        h_new = applied_field(grid, (step+1)*dt, params)-new_pm
        max_constraint_residual = max(max_constraint_residual,
            float(np.linalg.norm(grid.div @ (h_new+m_new))))
        previous, state = state, new_state
        pm_previous, pm_current = pm_current, new_pm

    return state, {"steps": steps, "magnetostatic_projection_applications_excluding_initial": reference_constraint_calls,
                   "max_shift": max_shift,
                   "min_velocity_symmetric_eigenvalue": min_velocity_symmetric_eigenvalue,
                   "max_constraint_residual": max_constraint_residual,
                   "max_velocity_constraint_residual": max_velocity_constraint_residual,
                   "max_middle_energy_identity_residual": max_step_energy_residual,
                   "max_transport_energy_identity_residual": max_transport_energy_residual,
                   "max_stage_norm_bound_violation": max_stage_gain_violation}


def frozen_grid_checks():
    params = physical_parameters()
    rows = []
    for n in (5,7,9):
        grid = Grid(n)
        state = initial_state(grid)
        w = grid.v @ state[:grid.nu_dof]
        a = state[grid.nu_dof:]
        b = applied_field(grid, 0.3, params)-grid.p @ a
        force, rotation, velocity, transport, shift = matrices(grid, a, b, w, params)
        (r11, r12, r22), _ = reaction(grid, b, params)
        reaction_matrix = np.block([[np.diag(r11),np.diag(r12)],
                                    [np.diag(r12),np.diag(r22)]])
        a0 = np.block([[velocity, -force], [rotation, reaction_matrix]])
        shifted = a0+shift*np.eye(a0.shape[0])
        least = float(np.min(np.linalg.eigvalsh((shifted+shifted.T)/2)))
        assert least >= -1e-10
        assert np.linalg.norm(transport+transport.T) < 1e-12
        assert np.linalg.norm(grid.p @ grid.p-grid.p) < 1e-10
        rows.append({"grid": n, "shift": shift, "shifted_operator_symmetric_min": least,
                     "projector_idempotence_residual": float(np.linalg.norm(grid.p @ grid.p-grid.p))})
    return rows


def continuum_identity_check():
    n = 32
    x, y = np.meshgrid(2*np.pi*np.arange(n)/n, 2*np.pi*np.arange(n)/n)
    k = np.fft.fftfreq(n, d=1/n)
    kx, ky = np.meshgrid(k,k)
    k2 = kx*kx+ky*ky
    inv = np.zeros_like(k2)
    np.divide(1,k2,out=inv,where=k2>0)
    def dx(f):
        return np.fft.ifft2(1j*kx*np.fft.fft2(f)).real
    def dy(f):
        return np.fft.ifft2(1j*ky*np.fft.fft2(f)).real
    m1 = 0.7+0.1*np.cos(x)+0.2*np.sin(y)
    m2 = 0.2+0.15*np.sin(x-y)
    dot_hat = kx*np.fft.fft2(m1)+ky*np.fft.fft2(m2)
    h1 = 0.4-np.fft.ifft2(kx*inv*dot_hat).real
    h2 = 0.1-np.fft.ifft2(ky*inv*dot_hat).real
    cross = m1*h2-m2*h1
    original = np.array([m1*dx(h1)+m2*dy(h1)+0.5*dy(cross),
                         m1*dx(h2)+m2*dy(h2)-0.5*dx(cross)])
    div = dx(m1)+dy(m2)
    curl = dx(m2)-dy(m1)
    product = m1*h1+m2*h2
    rewritten = 0.5*np.array([dx(product)-curl*h2-(m1+h1)*div,
                              dy(product)+curl*h1-(m2+h2)*div])
    error = float(np.max(np.abs(original-rewritten)))
    assert error < 1e-12
    return {"max_force_identity_error": error,
            "max_curl_field_error": float(np.max(np.abs(dx(h2)-dy(h1)))),
            "max_divergence_constraint_error": float(np.max(np.abs(dx(m1+h1)+dy(m2+h2))))}


def transverse_mode_check():
    grid = Grid(7)
    params = physical_parameters()
    m0, h0, rate = 0.7, 0.5, 3.0
    a = np.concatenate([np.full(grid.cells,m0),np.zeros(grid.cells)])
    b = np.concatenate([np.full(grid.cells,h0),np.zeros(grid.cells)])
    force, rotation, velocity, _, _ = matrices(grid,a,b,np.zeros(2*grid.cells),params)
    rates, _ = reaction(grid,b,params)
    inverse = local_inverse(grid,rate,0,rates)
    schur = rate*np.eye(grid.nu_dof)+velocity+force @ inverse @ rotation
    u = np.concatenate([np.zeros(grid.cells),np.sin(grid.x)])
    alpha = m0*h0/(4*(rate+params["perpendicular_rate"]))
    expected = rate*u+params["viscosity"]*np.concatenate([grid.lap @ u[:grid.cells],grid.lap @ u[grid.cells:]])
    expected -= alpha*np.concatenate([grid.dx @ grid.dx @ u[:grid.cells], grid.dx @ grid.dx @ u[grid.cells:]])
    error = float(np.linalg.norm(schur @ (grid.v.T @ u)-grid.v.T @ expected))
    assert error < 1e-11
    return {"residual_against_local_response_diffusion_formula": error,
            "coupling_induced_diffusion_coefficient": alpha}


if __name__ == "__main__":
    params = physical_parameters()
    grid = Grid(5)
    reference = initial_state(grid)
    nref = 4096
    for j in range(nref):
        reference = rk4_step(grid, j/nref, reference, 1/nref, params)
    reference_coarse = initial_state(grid)
    for j in range(nref//2):
        reference_coarse = rk4_step(grid, j/(nref//2), reference_coarse, 1/(nref//2), params)
    reference_difference = float(np.linalg.norm(reference-reference_coarse)/np.sqrt(grid.cells))
    assert reference_difference < 1e-9
    rows = []
    for steps in (16,32,64,128):
        final, row = run_scheme(grid, steps, params)
        row["rms_error_against_fine_RK4"] = float(np.linalg.norm(final-reference)/np.sqrt(grid.cells))
        if rows:
            row["observed_order"] = float(np.log2(rows[-1]["rms_error_against_fine_RK4"]/row["rms_error_against_fine_RK4"]))
        assert row["magnetostatic_projection_applications_excluding_initial"] == steps
        assert row["min_velocity_symmetric_eigenvalue"] > 0
        assert row["max_constraint_residual"] < 1e-10
        assert row["max_velocity_constraint_residual"] < 1e-10
        assert row["max_middle_energy_identity_residual"] < 1e-10
        assert row["max_transport_energy_identity_residual"] < 1e-10
        assert row["max_stage_norm_bound_violation"] < 1e-10
        rows.append(row)
    assert rows[-1]["observed_order"] > 1.85
    large_steps = []
    for tau in (0.5, 1.0, 3.0):
        _, row = run_scheme(grid, 4, params, total_time=4*tau)
        row["tau"] = tau
        assert row["min_velocity_symmetric_eigenvalue"] > 0
        assert row["max_constraint_residual"] < 1e-10
        assert row["max_stage_norm_bound_violation"] < 1e-10
        large_steps.append(row)
    zero = np.zeros(2*grid.cells)
    rates_zero, source_zero = reaction(grid, zero, params)
    q_zero = local_inverse(grid, 1, 0, rates_zero)
    assert np.linalg.norm(source_zero) == 0
    assert np.min(np.linalg.eigvalsh(q_zero)) > 0
    explicit_transport = []
    for courant in (0.5, 1.0, 2.0):
        z = -1j*courant
        radius = float(np.max(np.abs(np.roots([1, -(1+1.5*z), 0.5*z]))))
        assert radius > 1
        explicit_transport.append({"tau_times_frequency": courant, "AB2_spectral_radius": radius})
    output = {"scope": "Periodic 2D, fixed phase, beta=0, double relaxation, saturation, rotating field. Conditional coefficient bounds; no spatial convergence theorem or complete phase coupling.",
              "constraint_implementation": "A preassembled orthogonal gradient projector represents the Poisson solve; the count records projector applications, not timings of an implemented Poisson solver.",
              "parameters": params, "frozen_grid_checks": frozen_grid_checks(),
              "continuum_force_identity_check": continuum_identity_check(),
              "transverse_mode_local_response_check": transverse_mode_check(),
              "RK4_2048_vs_4096_rms_difference": reference_difference,
              "zero_field_local_inverse_smallest_eigenvalue": float(np.min(np.linalg.eigvalsh(q_zero))),
              "explicit_transport_negative_checks": explicit_transport,
              "temporal_convergence": rows, "large_step_checks": large_steps}
    Path(__file__).with_name("transport-magnetostatics-checks.json").write_text(
        json.dumps(output, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps(output, ensure_ascii=False, indent=2))
