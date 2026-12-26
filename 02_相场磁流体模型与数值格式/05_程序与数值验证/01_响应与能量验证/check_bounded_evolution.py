"""Complete bounded-domain time evolution and matched-model dense cost checks."""
from pathlib import Path
import argparse,json,time
import numpy as np
from bounded_response_model import BoundedModel,run_candidate,run_monolithic_midpoint,reference


def check_jacobian(model):
    rng=np.random.default_rng(721)
    rows=[]
    for t in (.0,.19):
        state=model.initial()+.002*rng.normal(size=model.dimension)
        direction=rng.normal(size=model.dimension)
        direction/=np.linalg.norm(direction)
        analytic=model.jacobian(t,state) @ direction
        independent=np.imag(model.rhs(t,state.astype(complex)+1j*1e-30*direction))/1e-30
        relative=float(np.linalg.norm(analytic-independent)/max(1.,np.linalg.norm(independent)))
        assert relative<1e-10
        rows.append({'time':t,'relative_directional_derivative_error':relative})
    return rows


def validate_candidate(row):
    for key in ('max_stage_energy_identity_residual','max_transport_energy_residual',
                'max_weak_energy_inequality_violation','max_magnetic_constraint_residual'):
        assert row[key]<1e-10,(key,row[key])
    assert row['min_velocity_schur_symmetric_eigenvalue']>0
    assert row['new_magnetic_constraint_applications']==row['steps']
    assert row['magnetic_response_applications']==row['steps']+1


def convergence(model,truth,steps_list):
    rows=[]
    for method,runner in (('local_response',run_candidate),('coupled_midpoint',run_monolithic_midpoint)):
        prior=None
        for steps in steps_list:
            state,row=runner(model,steps)
            row['method']=method
            row['L2_state_error']=float(np.linalg.norm(state-truth))
            if prior is not None:
                row['observed_order']=float(np.log2(prior/row['L2_state_error']))
            prior=row['L2_state_error']
            if method=='local_response':
                validate_candidate(row)
            else:
                assert row['max_midpoint_equation_residual']<3e-13
                assert row['max_magnetic_constraint_residual']<1e-10
            rows.append(row)
        assert rows[-1]['observed_order']>1.8
    return rows


def timed_pair(model,local_steps,coupled_steps,repeats=3):
    times={'local_response':[],'coupled_midpoint':[]}
    work={}
    # Interleave order to reduce one-sided warmup/order effects.
    for repeat in range(repeats):
        order=[('local_response',run_candidate,local_steps),('coupled_midpoint',run_monolithic_midpoint,coupled_steps)]
        if repeat%2:
            order.reverse()
        for name,runner,steps in order:
            start=time.perf_counter()
            state,row=runner(model,steps,diagnostics=False)
            elapsed=time.perf_counter()-start
            times[name].append(elapsed)
            work[name]=row
    return {'median_seconds':{key:float(np.median(value)) for key,value in times.items()},
            'all_seconds':times,'work':work}


def costs(model,truth,steps_list,targets=(1e-5,3e-6,1e-6)):
    errors={}
    for name,runner in (('local_response',run_candidate),('coupled_midpoint',run_monolithic_midpoint)):
        errors[name]=[]
        for steps in steps_list:
            state,_=runner(model,steps,diagnostics=False)
            errors[name].append({'steps':steps,'L2_state_error':float(np.linalg.norm(state-truth))})
    selected=[]
    cache={}
    for target in targets:
        best={name:next((row for row in data if row['L2_state_error']<=target),None)
              for name,data in errors.items()}
        if any(value is None for value in best.values()):
            selected.append({'target':target,'status':'step_range_insufficient','selection':best})
            continue
        pair=(best['local_response']['steps'],best['coupled_midpoint']['steps'])
        if pair not in cache:
            cache[pair]=timed_pair(model,*pair)
        timing=cache[pair]
        seconds=timing['median_seconds']
        selected.append({'target':target,'status':'both_pass','selection':best,**timing,
                         'local_over_coupled_elapsed_ratio':seconds['local_response']/seconds['coupled_midpoint']})
    return {'candidate_step_grid':list(steps_list),'error_sweep':errors,'matched_targets':selected}


def smoke():
    model=BoundedModel()
    print(json.dumps({'boundary':model.boundary_checks(),'jacobian':check_jacobian(model)},indent=2),flush=True)
    truth=reference(model,512)
    rows=convergence(model,truth,(8,16,32,64))
    print(json.dumps(rows,indent=2),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--smoke',action='store_true')
    args=parser.parse_args()
    if args.smoke:
        smoke()
        raise SystemExit(0)
    model=BoundedModel()
    boundary=model.boundary_checks()
    assert max(boundary.values())<1e-9
    jacobian=check_jacobian(model)
    print('Building independent bounded-domain RK4 references.',flush=True)
    truth=reference(model,4096)
    ref_difference=float(np.linalg.norm(truth-reference(model,2048)))
    assert ref_difference<1e-9
    rows=convergence(model,truth,(16,32,64,128))
    print('Time refinement and constraints checked; comparing matched error targets.',flush=True)
    benchmark=costs(model,truth,(8,16,32,64,128,256))
    large=[]
    for tau in (.5,1.,3.):
        _,row=run_candidate(model,4,total_time=4*tau)
        validate_candidate(row)
        row['dt']=tau
        large.append(row)
    extra=[]
    for n,vdegree,pdegree in ((5,1,3),(9,3,7)):
        other=BoundedModel(n,vdegree,pdegree)
        print(f'Checking additional bounded polynomial model: n={n}.',flush=True)
        ref_fine=reference(other,4096)
        difference=float(np.linalg.norm(ref_fine-reference(other,2048)))
        assert difference<1e-9
        extra.append({'quadrature_nodes_per_direction':n,'velocity_dofs':other.nv,
                      'magnetization_dofs':2*other.cells,'potential_dofs':other.npotential,
                      'boundary_checks':other.boundary_checks(),
                      'reference_2048_vs_4096_difference':difference,
                      'costs':costs(other,ref_fine,(8,16,32,64,128,256),targets=(1e-5,))})
    output={'scope':'2D unit square, no-slip divergence-free velocity, fixed phase, beta=0, anisotropic two-rate saturation model. Polynomial/Gauss weak spatial ODE; complete time evolution, not sparse FE or spatial convergence.',
            'comparison':'Same spatial ODE and independent RK4 reference; candidate uses BE startup, split midpoint, extrapolation and shift; baseline solves full nonlinear midpoint with checked analytic Newton Jacobian.',
            'cost_limitations':'Small dense prototypes; spatial setup/reference/diagnostics excluded from timing; stage assembly and solves included. Candidate builds a dense Cayley transport map with a matrix right-hand side, shared by both halves. Preassembled magnetic response applications are counted, not production Poisson solves. No scalable-solver speed claim.',
            'geometry':{'quadrature_nodes_per_direction':model.n,'velocity_dofs':model.nv,
                        'magnetization_dofs':2*model.cells,'potential_dofs':model.npotential},
            'parameters':model.params,'boundary_checks':boundary,'analytic_jacobian_checks':jacobian,
            'reference_2048_vs_4096_difference':ref_difference,
            'temporal_convergence':rows,'matched_accuracy_dense_benchmark':benchmark,
            'large_step_candidate_checks':large,'additional_spatial_models':extra}
    target=Path(__file__).with_name('bounded-evolution-checks.json')
    target.write_text(json.dumps(output,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(output,ensure_ascii=False,indent=2),flush=True)
