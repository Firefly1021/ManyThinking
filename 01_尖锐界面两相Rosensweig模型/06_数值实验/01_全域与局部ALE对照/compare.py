"""Paired free-decay benchmark for the FEALPy Rosensweig time step (Python 3.12)."""
import argparse
import csv
import json
import sys
from contextlib import ExitStack
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import numpy as np


def zero_sources(points, time, coefficients, physics):
    return {"f_u": np.zeros_like(points), "f_m": np.zeros_like(points),
            "f_w": np.zeros(points.shape[:-1])}


def initial_data(cfg, amplitude):
    from rosensweig.fem.mesh import Topology
    from rosensweig.fem.context import AssemblyContext
    from rosensweig.initialization import project_velocity, constrain_potential
    from rosensweig.equations.interface import assemble_interface_operators
    from rosensweig.state import State
    top, nodes = Topology.create(**cfg["mesh"])
    ctx = AssemblyContext(top, nodes, cfg["quadrature_order"], cfg["physics"])
    x, y = ctx.points.transpose(2, 0, 1)
    flow = amplitude * np.stack((0.5*np.sin(x)*np.cos(y/2),
                                 -np.cos(x)*np.sin(y/2)), axis=-1)
    tol = cfg["linear"]["residual_tolerance"]
    u = project_velocity(ctx, flow, tol)
    m = np.zeros(ctx.magnetization.dimension)
    ms = ctx.spaces.magnetization
    for node, dof in ms.node_to_scalar_dof[0].items():
        px, py = nodes[node]
        m[ms.scalar_dimension+dof] = 0.12*np.cos(px)*np.sin(py/2)
    phi = constrain_potential(ctx, m, tol)
    length = assemble_interface_operators(ctx).length
    state = State(0.,nodes.copy(),u,np.zeros(ctx.pressure.dimension),np.zeros(ctx.spin.dimension),
                  m,phi,nodes[top.interface_nodes].copy(),np.zeros(len(top.interface_nodes)),
                  np.zeros_like(nodes),float(np.sqrt(cfg["physics"]["gamma"]*length+cfg["physics"]["C0"])))
    return top, ctx, state


def run(args):
    sys.path.insert(0,str(Path(args.package).resolve()))
    import rosensweig.stepping as step
    from rosensweig.configuration import read_config
    from rosensweig.state import Formula
    from rosensweig.fem.mesh import signed_determinants

    cfg = read_config(Path(args.package)/"configs"/"single.json")
    cfg["mesh"].update(nx=args.nx,ny=2*args.nx,shift_fraction=0.)
    cfg["time"]["dt"]=args.dt
    start=perf_counter()
    top, ctx, state=initial_data(cfg,args.amplitude)
    initial_seconds=perf_counter()-start
    ref=state.nodes.copy()
    base_det=signed_determinants(ref,top.cells)
    states, contexts=[state],[ctx]
    start=perf_counter()
    local=None
    if args.mode!="global":
        if args.mode=="incremental":
            from incremental import IncrementalALE as Method
        else:
            from local import LocalALE as Method
        local=Method(top,ctx,cfg)
        local.coordinate_velocity=not args.legacy_grid_velocity
    setup_seconds=perf_counter()-start
    output=Path(args.output)
    output.parent.mkdir(parents=True,exist_ok=True)
    times={}
    def measured(name, function):
        def wrapped(*a,**kw):
            tick=perf_counter()
            value=function(*a,**kw)
            times[name]=times.get(name,0.)+perf_counter()-tick
            return value
        return wrapped
    with ExitStack() as stack:
        stack.enter_context(patch.object(step,"sources",zero_sources))
        if local:
            local.install(stack,step,validate=args.validate)
        for name, attr in (("context","AssemblyContext"),("history","prepare_history"),
                           ("assembly","assemble_main_system"),("main_solve","solve_main_system"),
                           ("magnetization","solve_magnetization"),("surface_assembly","assemble_interface_operators"),
                           ("surface_solve","solve_interface"),("mesh","solve_mesh_velocity")):
            stack.enter_context(patch.object(step,attr,measured(name,getattr(step,attr))))
        with output.open("w",newline="",encoding="utf-8") as f:
            writer=None
            prev_moved=np.zeros(len(top.cells),dtype=bool)
            for i in range(1,args.steps+1):
                formula = Formula.bdf1(args.dt) if i==1 else Formula.bdf2(args.dt)
                times.clear()
                tick=perf_counter()
                result=step.advance_one_step(top,states,contexts,formula,cfg)
                prev=states[0]
                states=[result.state,*states][:2]
                contexts=[result.context,*contexts][:2]
                duration=perf_counter()-tick
                s=result.state
                delta=s.X-prev.X
                normal_like=np.max(np.abs(delta[:,1]))/args.dt
                moved=np.any(np.any(s.nodes!=prev.nodes,axis=1)[top.cells],axis=1)
                coords=s.nodes[top.interface_nodes]
                row=dict(step=i,t=round(i*args.dt,10),seconds=duration,**times,
                         vertical_speed=normal_like,amplitude=np.max(np.abs(s.X[:,1]-np.pi)),
                         carrier_amplitude=np.max(np.abs(coords[:,1]-np.pi)),surface_length=result.diagnostics["Q"]**2-cfg["physics"]["C0"],
                         jac_min=result.diagnostics["minimum_step_jacobian"],
                         jac_ref=signed_determinants(s.nodes,top.cells).min()/base_det[0],
                         moved=int(sum(moved)),two_moved=int(sum(moved|prev_moved)),
                         cells=len(moved),residual=max(result.diagnostics[k] for k in
                         ("main_residual","magnetization_residual","interface_residual","elasticity_residual")),
                         solve_u_norm=np.linalg.norm(s.u),spin_norm=np.linalg.norm(s.w),mag_norm=np.linalg.norm(s.m),
                         **{f"height_{j}":v for j,v in enumerate(s.X[:,1])})
                if local:
                    row.update(local.stats)
                if writer is None:
                    writer=csv.DictWriter(f,fieldnames=row)
                    writer.writeheader()
                writer.writerow(row)
                f.flush()
                prev_moved=moved
    meta=dict(mode=args.mode,steps=args.steps,nx=args.nx,dt=args.dt,amplitude=args.amplitude,
              old_grid_extrapolation=args.mode=="global" or args.legacy_grid_velocity,
              validation=args.validate,initial_seconds=initial_seconds,setup_seconds=setup_seconds)
    output.with_suffix(".json").write_text(json.dumps(meta,indent=2),encoding="utf-8")
    print(json.dumps(meta),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--package",required=True)
    p.add_argument("--mode",choices=["global","local","incremental"],required=True)
    p.add_argument("--output",required=True)
    p.add_argument("--nx",type=int,default=8)
    p.add_argument("--dt",type=float,default=.1)
    p.add_argument("--steps",type=int,default=80)
    p.add_argument("--amplitude",type=float,default=.26)
    p.add_argument("--validate",action="store_true")
    p.add_argument("--legacy-grid-velocity",action="store_true")
    run(p.parse_args())
