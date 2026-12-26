"""Finite-element energy pairing with a multiplier replacing curvature.

Fixed flat geometry and magnetic data: solve an unsteady Stokes/interface block,
then compute actual DG magnetization derivatives and the differentiated scalar
potential solve. This checks instantaneous magnetic energy, not a complete
ferrofluid time step, convergence, or an interface topology change.
"""

from pathlib import Path
import itertools
import json

import numpy as np

from check_full_magnetic_pairing import simplex_rule, shape_quadratic
from check_interface_trace_enrichment import build_case, plane_section, clip_convex_polygon, lower_volume
from check_maxwell_transmission_consistency import phase_simplices, clip_polygon


def surface_pieces(points, level, phase=None):
    points = list(points)
    if phase is not None:
        if len(points) == 2:
            p, q = points
            sp, sq = p[-1]-level, q[-1]-level
            pin, qin = (sp <= 0, sq <= 0) if phase == 0 else (sp >= 0, sq >= 0)
            if pin and qin:
                return [np.array(points)]
            if not pin and not qin:
                return []
            cut = p+sp/(sp-sq)*(q-p)
            return [np.array([p, cut] if pin else [cut, q])]
        points = clip_polygon(points, level, phase == 0)
    if len(points) < 2:
        return []
    if len(points) == 2:
        return [np.array(points)]
    return [np.array([points[0], points[j], points[j+1]])
            for j in range(1, len(points)-1)]


def rotation(gradient, m):
    if len(m) == 2:
        return .5*(gradient[1, 0]-gradient[0, 1])*np.array([-m[1], m[0]])
    curl = np.array([gradient[2, 1]-gradient[1, 2],
                     gradient[0, 2]-gradient[2, 0],
                     gradient[1, 0]-gradient[0, 1]])
    return .5*np.cross(curl, m)


def run(d, field_scale=1., nonmagnetic_second_phase=False):
    data = build_case(d, 3 if d == 2 else 2, 4 if d == 2 else 2,
                      return_operators=True)
    dt, gamma, level = data['step'], data['gamma'], data['level']
    cells, pairs = data['cells'], data['pairs']
    ndof = d*len(data['quadratic_nodes'])
    m_values = [field_scale*data['m1'], field_scale*data['m2']]
    if nonmagnetic_second_phase:
        m_values[1] = np.zeros(d)
    applied = np.zeros(d)
    applied[0] = .7*field_scale
    initial_phi_rhs = np.zeros(len(data['vertices']))
    for cell in cells:
        volume1 = lower_volume(cell, level, d)
        initial_phi_rhs[cell['linear_ids']] -= cell['gradients'] @ (
            volume1*m_values[0]+(cell['volume']-volume1)*m_values[1])
    initial_phi = np.linalg.solve(data['potential_matrix'], np.append(initial_phi_rhs, 0))[:-1]
    fields = np.array([applied+initial_phi[cell['linear_ids']]@cell['gradients'] for cell in cells])
    susceptibilities, times = [1.7, .8], [.9, 1.3]
    if nonmagnetic_second_phase:
        susceptibilities[1] = 0.
    trace_geometry = np.zeros(len(data['interface_nodes']))
    trace_fluid = np.zeros(ndof)
    bulk_force, wall_force = np.zeros(ndof), np.zeros(ndof)
    phase_quadratures, sections = [], []
    for cell, h in zip(cells, fields):
        cell_quadratures = []
        for phase, m in enumerate(m_values):
            entries = []
            skew = .5*(np.outer(m, h)-np.outer(h, m))
            for piece in phase_simplices(cell['coordinates'], level, phase == 0):
                for point, weight in simplex_rule(piece, 3):
                    bary = np.append(1., point) @ cell['inverse']
                    shape, derivatives = shape_quadratic(bary, cell['gradients'], pairs)
                    force = .5*(m@h)*derivatives + derivatives @ skew.T
                    for node, value in zip(cell['quadratic_ids'], force):
                        bulk_force[d*node:d*node+d] += weight*value
                    entries.append((point, weight, bary, shape, derivatives))
            cell_quadratures.append(entries)
            for ids in itertools.combinations(range(d+1), d):
                face = cell['coordinates'][list(ids)]
                for axis in range(d):
                    for side in (0., 1.):
                        if not np.all(abs(face[:, axis]-side) < 1.e-12):
                            continue
                        normal = np.zeros(d)
                        normal[axis] = 2*side-1
                        for piece in surface_pieces(face, level, phase):
                            for point, weight in simplex_rule(piece, 4):
                                bary = np.append(1., point) @ cell['inverse']
                                shape, _ = shape_quadratic(bary, cell['gradients'], pairs)
                                for node, value in zip(cell['quadratic_ids'], shape):
                                    wall_force[d*node:d*node+d] += weight*value*(skew@normal)
        phase_quadratures.append(cell_quadratures)
        section = plane_section(cell['coordinates'], level)
        sections.append([] if section is None else surface_pieces(section, level))

    surface_elements = []
    for sigma in data['interface_cells']:
        coordinates = data['interface_nodes'][list(sigma)]
        inverse = np.linalg.inv(np.column_stack([np.ones(d), coordinates[:, :-1]]))
        surface_elements.append((list(sigma), inverse))

    # V is only piecewise affine on the independent interface mesh. Split
    # every bulk cut section also at that mesh before integrating its motion.
    sections = []
    for cell in cells:
        section = plane_section(cell['coordinates'], level)
        pieces = []
        if section is not None:
            for sigma in data['interface_cells']:
                coordinates = data['interface_nodes'][list(sigma)]
                if d == 2:
                    left = max(coordinates[:, 0].min(), min(p[0] for p in section))
                    right = min(coordinates[:, 0].max(), max(p[0] for p in section))
                    if right > left+1.e-12:
                        pieces.append(np.array([[left, level], [right, level]]))
                else:
                    polygon = clip_convex_polygon(np.array(section)[:, :2], coordinates[:, :2])
                    for j in range(1, len(polygon)-1):
                        triangle = np.array([np.append(polygon[0], level),
                                             np.append(polygon[j], level),
                                             np.append(polygon[j+1], level)])
                        if np.linalg.norm(np.cross(triangle[1]-triangle[0], triangle[2]-triangle[0])) > 1.e-12:
                            pieces.append(triangle)
        sections.append(pieces)

    def surface_basis(point):
        for sigma, inverse in surface_elements:
            bary = np.append(1., point[:-1]) @ inverse
            if min(bary) >= -1.e-10:
                return sigma, bary
        raise AssertionError('interface point outside interface mesh')

    def surface_velocity(point, coefficients):
        sigma, bary = surface_basis(point)
        return bary @ coefficients[sigma]

    for cell, h, pieces in zip(cells, fields, sections):
        value = (m_values[0]-m_values[1])@h
        for piece in pieces:
            for point, weight in simplex_rule(piece, 4):
                sigma, surface_bary = surface_basis(point)
                trace_geometry[sigma] += weight*value*surface_bary
                bary = np.append(1., point) @ cell['inverse']
                shape, _ = shape_quadratic(bary, cell['gradients'], pairs)
                normal_dofs = [d*node+d-1 for node in cell['quadratic_ids']]
                trace_fluid[normal_dofs] += weight*value*shape

    def magnetic_derivative(u_full, v):
        phi_rhs = np.zeros(len(data['vertices']))
        self_derivative, dissipation = 0., 0.
        for cell, h, quadratures, cell_sections in zip(cells, fields, phase_quadratures, sections):
            local_u = u_full.reshape(-1, d)[cell['quadratic_ids']]
            nlocal = d+1
            for phase, m in enumerate(m_values):
                mass = np.zeros((nlocal, nlocal))
                residual = np.zeros((nlocal, d))
                integral_basis = np.zeros(nlocal)
                chi, tau = susceptibilities[phase], times[phase]
                if chi == 0:
                    assert np.linalg.norm(m) == 0
                    continue
                for point, weight, bary, shape, derivatives in quadratures[phase]:
                    gradient_u = local_u.T @ derivatives
                    equation = (.5*np.trace(gradient_u)*m-rotation(gradient_u, m)
                                +(m-chi*h)/tau)
                    mass += weight*np.outer(bary, bary)
                    integral_basis += weight*bary
                    residual += weight*np.outer(bary, equation)
                    dissipation += weight/(tau*chi)*np.linalg.norm(m-chi*h)**2
                for piece in cell_sections:
                    for point, weight in simplex_rule(piece, 4):
                        bary = np.append(1., point) @ cell['inverse']
                        shape, _ = shape_quadratic(bary, cell['gradients'], pairs)
                        relative = (shape @ local_u)[-1]-surface_velocity(point, v)
                        residual -= .5*weight*relative*(1 if phase == 0 else -1)*np.outer(bary, m)
                if not np.any(integral_basis):
                    continue
                mdot = np.linalg.solve(mass, -residual)
                assert np.max(abs(mass@mdot+residual)) < 1.e-12
                integral_mdot = integral_basis @ mdot
                self_derivative += (m/chi) @ integral_mdot
                phi_rhs[cell['linear_ids']] -= cell['gradients'] @ integral_mdot
            for piece in cell_sections:
                for point, weight in simplex_rule(piece, 4):
                    speed = surface_velocity(point, v)
                    phi_rhs[cell['linear_ids']] -= weight*speed*(cell['gradients']@(m_values[0]-m_values[1]))
                    self_jump = sum((1 if i == 0 else -1)*(m@m)/(2*chi)
                                    for i, (m, chi) in enumerate(zip(m_values, susceptibilities)) if chi > 0)
                    self_derivative += weight*speed*self_jump
        phi_dot = np.linalg.solve(data['potential_matrix'], np.append(phi_rhs, 0))[:-1]
        field_derivative = sum(cell['volume']*(h @ (phi_dot[cell['linear_ids']] @ cell['gradients']))
                               for cell, h in zip(cells, fields))
        # This differentiated potential solve is solely a verification step.
        derivative = self_derivative+field_derivative
        identity = (derivative+dissipation-bulk_force@u_full
                    +.5*trace_fluid@u_full+.5*trace_geometry@v)
        assert abs(identity) < 2.e-10, dict(identity=identity, self_derivative=self_derivative,
            field_derivative=field_derivative, dissipation=dissipation,
            bulk=bulk_force@u_full, fluid_trace=.5*trace_fluid@u_full,
            geometry_trace=.5*trace_geometry@v)
        return derivative, dissipation, float(identity)

    basis = data['solenoidal']
    mass, viscosity, coupling = (data['reduced_mass'], data['reduced_viscosity'],
                                 data['reduced_coupling'])
    lumped = np.diag(data['interface_mass'].sum(axis=1))
    stiffness = data['interface_stiffness']
    nu, nv = len(mass), len(lumped)
    matrix = np.block([[mass/dt+viscosity, np.zeros((nu, nv)), -coupling.T],
                       [np.zeros((nv, nu)), gamma*dt*stiffness, lumped],
                       [-coupling, lumped, np.zeros((nv, nv))]])
    result = {}
    multiplier_state = None
    for mode in ('curvature_baseline', 'interface_multiplier'):
        if mode == 'interface_multiplier':
            force = bulk_force-.5*trace_fluid-wall_force
            geometry_rhs = .5*trace_geometry
        else:
            force = bulk_force-trace_fluid-wall_force
            geometry_rhs = np.zeros(nv)
        rhs = np.concatenate([data['fluid_rhs']-basis.T@force, geometry_rhs, np.zeros(nv)])
        solution = np.linalg.solve(matrix, rhs)
        u, v, multiplier = solution[:nu], solution[nu:nu+nv], solution[nu+nv:]
        full_u = basis @ u
        derivative, dissipation, magnetic_residual = magnetic_derivative(full_u, v)
        mechanical_power = u@(mass/dt+viscosity)@u-data['fluid_rhs']@u
        geometry_power = gamma*dt*v@stiffness@v
        wall_power = wall_force@full_u
        total_residual = mechanical_power+geometry_power+derivative+dissipation-wall_power
        old_remainder = .5*(trace_fluid@full_u-trace_geometry@v)
        closure_check = total_residual if mode == 'interface_multiplier' else total_residual-old_remainder
        assert abs(closure_check) < 3.e-10, dict(mode=mode, total=total_residual,
            old_remainder=old_remainder, mechanical=mechanical_power,
            geometry=geometry_power, magnetic=derivative+dissipation, wall=wall_power)
        geometry_residual = gamma*dt*stiffness@v+lumped@multiplier-geometry_rhs
        kinetic_residual = lumped@v-coupling@u
        result[mode] = dict(matrix_unknowns=len(solution),
                           block_equation_residual=float(np.max(abs(matrix@solution-rhs))),
                           kinematic_equation_residual=float(np.max(abs(kinetic_residual))),
                           geometry_equation_residual=float(np.max(abs(geometry_residual))),
                           magnetic_energy_derivative=float(derivative),
                           magnetic_relaxation_dissipation=float(dissipation),
                           magnetic_power_identity_residual=magnetic_residual,
                           wall_power=float(wall_power),
                           old_interface_remainder=float(old_remainder),
                           total_power_balance_residual=float(total_residual),
                           volume_flux=float(lumped.sum(axis=0)@v),
                           velocity=u, interface_velocity=v)
        if mode == 'interface_multiplier':
            multiplier_state = np.concatenate([u, v])
    assert result['interface_multiplier']['matrix_unknowns'] == result['curvature_baseline']['matrix_unknowns']
    if field_scale != 0:
        assert abs(result['interface_multiplier']['old_interface_remainder']) > 1.e-8
        assert abs(result['curvature_baseline']['total_power_balance_residual']) > 1.e-8
    else:
        assert np.linalg.norm(result['interface_multiplier']['velocity']-result['curvature_baseline']['velocity']) < 1.e-12
        assert np.linalg.norm(result['interface_multiplier']['interface_velocity']-result['curvature_baseline']['interface_velocity']) < 1.e-12
    for entry in result.values():
        del entry['velocity'], entry['interface_velocity']
    result.update(dimension=d, magnetic_field_scale=field_scale,
                  nonmagnetic_second_phase=nonmagnetic_second_phase,
                  bulk_elements=len(cells), interface_vertices=nv,
                  reduced_matrix_condition_number=float(np.linalg.cond(matrix)),
                  multiplier_dofs=nv, extra_interface_dofs=0,
                  extra_magnetic_potential_dofs=0,
                  _state=multiplier_state, scope=__doc__)
    return result


if __name__ == '__main__':
    results = []
    for d in (2, 3):
        records = [run(d, scale) for scale in (1., .1, 0.)]
        full, small, zero = [r.pop('_state') for r in records]
        scaling_error = np.linalg.norm(small-zero-.01*(full-zero))
        assert scaling_error < 1.e-11
        for r in records:
            r['frozen_block_quadratic_field_scaling_error'] = float(scaling_error)
        results.extend(records)
        nonmagnetic = run(d, 1., nonmagnetic_second_phase=True)
        del nonmagnetic['_state']
        results.append(nonmagnetic)
    target = Path(__file__).with_name('interface-multiplier-energy-results.json')
    target.write_text(json.dumps(results, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(results, ensure_ascii=False, indent=2))
