"""Maxwell transmission/weak-force patch tests, not a coupled FHD solver.

Compare background P1 potential with a continuous ridge enrichment.  The
manufactured magnetization is affine in each phase and m=-grad(phi_exact).
Thus the Neumann magnetostatic equation is satisfied exactly in the continuum.
The weak-force test velocity is a smooth polynomial, divergence free, with zero
normal velocity.  In 3D its tangential traces on the y walls agree, and the net
wall torque work cancels for this particular manufactured field.  It is not
represented as an actual P2 velocity solution.
"""

from pathlib import Path
import itertools
import json
import math

import numpy as np

from check_full_magnetic_pairing import mesh, simplex_rule
from check_interface_trace_enrichment import plane_section


def clip_polygon(points, level, lower):
    output = []
    for p, q in zip(points, points[1:] + points[:1]):
        sp, sq = p[-1] - level, q[-1] - level
        pin, qin = (sp <= 0, sq <= 0) if lower else (sp >= 0, sq >= 0)
        if pin:
            output.append(p)
        if pin != qin:
            output.append(p + sp / (sp - sq) * (q - p))
    return output


def phase_simplices(coordinates, level, lower):
    """Exact convex clipping, followed by a positive simplex partition."""
    d = coordinates.shape[1]
    signed = coordinates[:, -1] - level
    if np.all(signed < 0) if lower else np.all(signed > 0):
        return [coordinates]
    if np.all(signed > 0) if lower else np.all(signed < 0):
        return []
    if d == 2:
        polygon = clip_polygon(list(coordinates), level, lower)
        return [np.array([polygon[0], polygon[j], polygon[j + 1]])
                for j in range(1, len(polygon) - 1)]
    faces = []
    for ids in itertools.combinations(range(d + 1), d):
        polygon = clip_polygon(list(coordinates[list(ids)]), level, lower)
        if len(polygon) >= 3:
            faces.append(polygon)
    section = plane_section(coordinates, level)
    if section is not None:
        faces.append(list(section))
    center = np.mean(np.concatenate(faces), axis=0)
    pieces = []
    for polygon in faces:
        for j in range(1, len(polygon) - 1):
            tet = np.array([center, polygon[0], polygon[j], polygon[j + 1]])
            if abs(np.linalg.det((tet[1:] - tet[0]).T)) > 1.e-16:
                pieces.append(tet)
    return pieces


def quadrature(pieces, order):
    items = [item for piece in pieces for item in simplex_rule(piece, order)]
    if not items:
        return None, None
    points, weights = zip(*items)
    return np.array(points), np.array(weights)


def material(points, phase, level):
    d = points.shape[1]
    a = [.9, -.2][phase]
    slopes = np.array(([.6, -.25] if phase == 0 else [-.3, .15])[:d - 1])
    normal_m = a + points[:, :-1] @ slopes
    m = np.column_stack([(points[:, -1] - level)[:, None] * slopes,
                         normal_m])
    grad_m = np.zeros((d, d))
    grad_m[:-1, -1] = slopes
    grad_m[-1, :-1] = slopes
    return m, grad_m


def velocity(points):
    """A polynomial stream function in coordinates x and z, extended in d=3."""
    d = points.shape[1]
    x, z = points[:, 0], points[:, -1]
    f, g = x*x*(1-x)**2, z*z*(1-z)**2
    fp, gp = 2*x*(1-x)*(1-2*x), 2*z*(1-z)*(1-2*z)
    fpp, gpp = 2-12*x+12*x*x, 2-12*z+12*z*z
    v = np.zeros_like(points)
    v[:, 0], v[:, -1] = f*gp, -fp*g
    gradient = np.zeros((len(points), d, d))
    gradient[:, 0, 0], gradient[:, 0, -1] = fp*gp, f*gpp
    gradient[:, -1, 0], gradient[:, -1, -1] = -fpp*g, -fp*gp
    assert np.max(abs(np.trace(gradient, axis1=1, axis2=2))) < 1.e-14
    return v, gradient


def rotation(gradient, m):
    if m.shape[1] == 2:
        curl = gradient[:, 1, 0] - gradient[:, 0, 1]
        return curl[:, None] * np.column_stack([-m[:, 1], m[:, 0]])
    curl = np.column_stack([gradient[:, 2, 1]-gradient[:, 1, 2],
                            gradient[:, 0, 2]-gradient[:, 2, 0],
                            gradient[:, 1, 0]-gradient[:, 0, 1]])
    return np.cross(curl, m)


def stress(h, m):
    d = h.shape[1]
    return (np.einsum('qi,qj->qij', h, h)
            + .5*(np.einsum('qi,qj->qij', h, m)
                   + np.einsum('qi,qj->qij', m, h))
            - .5*np.sum(h*h, axis=1)[:, None, None]*np.eye(d))


def add_divergent_bubble(points, v, gradient):
    factors = points*(1-points)
    bubble = np.prod(factors, axis=1)
    derivative = np.column_stack([
        (1-2*points[:, j])*np.prod(np.delete(factors, j, axis=1), axis=1)
        for j in range(points.shape[1])])
    result_v, result_gradient = v.copy(), gradient.copy()
    result_v[:, 0] += bubble
    result_gradient[:, 0, :] += derivative
    return result_v, result_gradient


def run(d, divisions, enriched):
    level = 1/3
    vertices, _, cells, _, _ = mesh(d, divisions)
    cut_nodes = sorted(set(i for cell in cells
                           if min(cell['coordinates'][:, -1]) < level
                           < max(cell['coordinates'][:, -1])
                           for i in cell['linear_ids'])) if enriched else []
    extra = {i: len(vertices)+k for k, i in enumerate(cut_nodes)}
    ndof = len(vertices)+len(extra)
    stiffness, rhs, mean = np.zeros((ndof, ndof)), np.zeros(ndof), np.zeros(ndof)
    applied = np.zeros(d)
    applied[0], applied[-1] = .4, 1.3

    def basis(cell, points, phase):
        bary = np.column_stack([np.ones(len(points)), points]) @ cell['inverse']
        gradients = np.broadcast_to(cell['gradients'], (len(points), d+1, d))
        ids = cell['linear_ids'].copy()
        if not enriched or not any(i in extra for i in ids):
            return ids, bary, gradients
        # rho is continuous, supported only on cut cells, and zero at bulk nodes.
        nodal_distance = abs(cell['coordinates'][:, -1]-level)
        rho = divisions*(bary @ nodal_distance - abs(points[:, -1]-level))
        grho = divisions*(nodal_distance @ cell['gradients'])
        grho = np.broadcast_to(grho, (len(points), d)).copy()
        grho[:, -1] -= divisions*(-1 if phase == 0 else 1)
        positions = [k for k, i in enumerate(ids) if i in extra]
        newvalues = rho[:, None]*bary[:, positions]
        newgrads = (rho[:, None, None]*gradients[:, positions]
                    + bary[:, positions, None]*grho[:, None, :])
        return (ids+[extra[ids[k]] for k in positions],
                np.column_stack([bary, newvalues]),
                np.concatenate([gradients, newgrads], axis=1))

    for cell in cells:
        for phase in range(2):
            points, weights = quadrature(phase_simplices(cell['coordinates'], level, phase == 0), 3)
            if points is None:
                continue
            ids, values, gradients = basis(cell, points, phase)
            m, _ = material(points, phase, level)
            stiffness[np.ix_(ids, ids)] += np.einsum('q,qid,qjd->ij', weights, gradients, gradients)
            rhs[ids] -= np.einsum('q,qid,qd->i', weights, gradients, m)
            mean[ids] += weights @ values
    matrix = np.block([[stiffness, mean[:, None]], [mean[None, :], np.zeros((1, 1))]])
    phi = np.linalg.solve(matrix, np.append(rhs, 0))[:-1]
    algebra_residual = float(np.max(abs(stiffness @ phi-rhs)))
    field_error2, trace_error2 = 0., 0.
    paired, exact_paired, exact_stress, direct_stress_volume = 0., 0., 0., 0.
    general_paired, general_stress, pressure_correction = 0., 0., 0.
    face_flux_error2 = 0.
    for cell in cells:
        volume_sum = 0.
        for phase in range(2):
            points, weights = quadrature(phase_simplices(cell['coordinates'], level, phase == 0), 6)
            if points is None:
                continue
            volume_sum += sum(weights)
            ids, _, gradients = basis(cell, points, phase)
            h = applied+np.einsum('i,qid->qd', phi[ids], gradients)
            m, grad_m = material(points, phase, level)
            exact_h = applied-m
            v, grad_v = velocity(points)
            advective = v @ grad_m.T
            rotational = .5*rotation(grad_v, m)
            paired += weights @ np.sum((advective-rotational)*h, axis=1)
            exact_paired += weights @ np.sum((advective-rotational)*exact_h, axis=1)
            exact_stress += np.einsum('q,qij,qij->', weights, stress(exact_h, m), grad_v)
            direct_stress_volume += np.einsum('q,qij,qij->', weights, stress(h, m), grad_v)
            general_v, general_gradient = add_divergent_bubble(points, v, grad_v)
            divergence = np.trace(general_gradient, axis1=1, axis2=2)
            general_paired += weights @ np.sum((general_v @ grad_m.T
                + .5*divergence[:, None]*m
                - .5*rotation(general_gradient, m))*exact_h, axis=1)
            pressure_correction += .5*weights @ (divergence*np.sum(m*exact_h, axis=1))
            general_stress += np.einsum('q,qij,qij->', weights, stress(exact_h, m), general_gradient)
            field_error2 += weights @ np.sum((h-exact_h)**2, axis=1)
        assert abs(volume_sum-cell['volume']) < 3.e-12
        section = plane_section(cell['coordinates'], level)
        if section is None:
            continue
        surface_pieces = ([np.array(section)] if d == 2 else
                          [np.array([section[0], section[j], section[j+1]])
                           for j in range(1, len(section)-1)])
        points, weights = quadrature(surface_pieces, 6)
        traces, exact_traces, ms = [], [], []
        for phase in range(2):
            ids, _, gradients = basis(cell, points, phase)
            traces.append(applied+np.einsum('i,qid->qd', phi[ids], gradients))
            m, _ = material(points, phase, level)
            ms.append(m)
            exact_traces.append(applied-m)
        average = .5*(traces[0]+traces[1])
        exact_average = .5*(exact_traces[0]+exact_traces[1])
        v, _ = velocity(points)
        jump = ms[0]-ms[1]
        paired -= weights @ (v[:, -1]*np.sum(jump*average, axis=1))
        exact_paired -= weights @ (v[:, -1]*np.sum(jump*exact_average, axis=1))
        general_v, _ = add_divergent_bubble(points, *velocity(points))
        general_paired -= weights @ (general_v[:, -1]*np.sum(jump*exact_average, axis=1))
        trace_error2 += weights @ np.sum((average-exact_average)**2, axis=1)
        flux_jump = (traces[0]+ms[0]-traces[1]-ms[1])[:, -1]
        face_flux_error2 += weights @ flux_jump**2
    assert abs(exact_stress-exact_paired) < 3.e-12
    assert abs(general_stress-general_paired-pressure_correction) < 3.e-12
    assert abs(pressure_correction) > 1.e-6
    return {'dimension': d, 'divisions': divisions, 'cut_fraction': (divisions/3)%1,
            'potential': 'P1+continuous_ridge' if enriched else 'background_P1',
            'base_dofs': len(vertices), 'enrichment_dofs': len(extra),
            'potential_equation_residual': algebra_residual,
            'field_L2_error': math.sqrt(max(0, field_error2)),
            'average_interface_field_L2_error': math.sqrt(max(0, trace_error2)),
            'interface_normal_flux_jump_L2': math.sqrt(max(0, face_flux_error2)),
            'exact_stress_weak_work': exact_stress,
            'exact_paired_identity_error': exact_paired-exact_stress,
            'general_test_pressure_correction': pressure_correction,
            'general_test_identity_error': general_paired+pressure_correction-general_stress,
            'computed_paired_weak_work': paired,
            'weak_work_error': paired-exact_stress,
            # In d=2 the chosen v vanishes on every wall.  In d=3 its
            # tangential y-wall trace is nonzero and discrete boundary work
            # has not been evaluated here, so do not report that comparison.
            'direct_stress_weak_work': direct_stress_volume if d == 2 else None,
            'direct_stress_weak_work_error': direct_stress_volume-exact_stress if d == 2 else None}


if __name__ == '__main__':
    results = []
    # Two fixed fractional cuts in 2D, plus independent 3D checks.
    for d, levels in [(2, [4, 5, 10, 11, 16, 17, 22, 23]), (3, [4, 5, 7, 8])]:
        for n in levels:
            for enriched in (False, True):
                record = run(d, n, enriched)
                results.append(record)
                print(json.dumps(record), flush=True)
    target = Path(__file__).with_name('maxwell-transmission-consistency-results.json')
    target.write_text(json.dumps({'scope': __doc__, 'results': results}, indent=2), encoding='utf-8')
