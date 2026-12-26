"""Fixed connectivity, graph envelopes, simultaneous block restoration and half-density histories."""
from copy import copy
from heapq import heappop, heappush
from time import perf_counter
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np

from rosensweig.equations import coupled, magnetic
from rosensweig.equations.flow import FlowOperators, assemble_flow_operators
from rosensweig.fem.context import AssemblyContext
from rosensweig.fem.mesh import signed_determinants
from rosensweig.fem.quadrature import assemble_matrix
from rosensweig.history import ExtrapolatedFields, HistoryLoads
from rosensweig.linear import LinearResult


class LocalALE:
    def __init__(self, top, ctx, cfg):
        self.top, self.template, self.dt = top, ctx, cfg["time"]["dt"]
        self.ref=np.asarray(ctx.mesh.node).copy()
        self.edges=[{} for _ in self.ref]
        self.stars=[[] for _ in self.ref]
        for k, tri in enumerate(top.cells):
            lengths=[np.linalg.norm(self.ref[i]-self.ref[j]) for i,j in zip(tri,np.roll(tri,1))]
            weight=.92*(2*ctx.area[k]/max(lengths))/(2*np.sqrt(2))
            for i,j in zip(tri,np.roll(tri,1)):
                self.stars[i].append(k)
                self.edges[i][j]=self.edges[j][i]=min(weight,self.edges[i].get(j,np.inf))
        self.wall=np.column_stack(((self.ref[:,0]==top.box[0])|(self.ref[:,0]==top.box[1]),
                                   (self.ref[:,1]==top.box[2])|(self.ref[:,1]==top.box[3])))
        self.surface=set(top.interface_nodes)
        self.group={}
        # Pair consecutive body vertices along each column, starting at the interface.
        for x in np.unique(self.ref[:,0]):
            for sign in (-1,1):
                ids=np.flatnonzero((self.ref[:,0]==x)&(sign*(self.ref[:,1]-np.pi)>0))
                ids=sorted(ids,key=lambda i:abs(self.ref[i,1]-np.pi))
                for i,j in zip(ids[::2],ids[1::2]):
                    if j in self.edges[i]:
                        self.group[i]=self.group[j]=(int(i),int(j))
        self.old_support=set()
        self.planned_nodes=self.ref
        self.planned=np.empty(0,dtype=int)
        self.planned_vertices=np.empty(0,dtype=int)
        self.moved=self.previous=self.planned
        self.last_context=ctx
        self.ref_edges=self.edge_matrices(self.ref,top.cells)
        self.inv_coeff=np.linalg.inv(ctx.spaces.potential.coeff)
        self.potential_full=magnetic.assemble_potential_operator
        self.operator_cache={}
        self.flow_cache={}
        self.samples={}
        self.stats={}

    @staticmethod
    def edge_matrices(nodes,cells):
        vertices=nodes[cells]
        return (vertices[:,1:]-vertices[:,:1]).transpose(0,2,1)

    def propagate(self, anchors, groups):
        # Zero internal weights implement contraction without altering the FE connectivity.
        envelopes=[]
        reached=set()
        for d in range(2):
            signs=[]
            for sign in (1,-1):
                best={}
                queue=[]
                for i,g in anchors.items():
                    v=sign*g[d]
                    if v>0:
                        best[i]=v
                        heappush(queue,(-v,i))
                while queue:
                    neg,i=heappop(queue)
                    if -neg<best[i]:
                        continue
                    for j,b in self.edges[i].items():
                        left=-neg-(0. if self.group.get(i) in groups and self.group.get(i)==self.group.get(j) else b)
                        if left>best.get(j,0.):
                            best[j]=left
                            heappush(queue,(-left,j))
                signs.append(best)
                reached.update(best)
            envelopes.append(signs)
        offsets={i:np.array([a.get(i,0.)-b.get(i,0.) for a,b in envelopes]) for i in reached}
        zero=np.zeros(2)
        def value(i):
            return offsets.get(i,zero)
        tol=2e-13
        feasible=(all(np.max(abs(value(i)-g))<tol for i,g in anchors.items())
                  and all(np.all(abs(value(i)[self.wall[i]])<tol) for i in reached))
        if feasible:
            for i in reached:
                for j,b in self.edges[i].items():
                    weight=0 if self.group.get(i) in groups and self.group.get(i)==self.group.get(j) else b
                    if np.max(abs(value(i)-value(j)))>weight+tol:
                        return offsets,reached,False
        return offsets,reached,feasible

    def motion(self, ctx, interface_velocity, physics, tolerance):
        start=perf_counter()
        old=np.asarray(ctx.mesh.node)
        ids=self.top.interface_nodes
        new_surface=old[ids]+self.dt*interface_velocity
        for d in range(2):
            fixed=self.wall[ids,d]
            new_surface[fixed,d]=self.ref[ids[fixed],d]
        anchors=dict(zip(ids,new_surface-self.ref[ids]))
        s,found,ok=self.propagate(anchors,set())
        if not ok:
            raise ValueError("Interface and wall data violate the original graph bounds")
        candidates={self.group[i] for i in found|self.old_support if i in self.group}
        zero=np.zeros(2)
        trial=any(np.any(s.get(i,zero)!=s.get(j,zero)) for i,j in candidates)
        t_candidates=perf_counter()-start
        start=perf_counter()
        coordinated=False
        if trial:
            alt,_,coordinated=self.propagate(anchors,candidates)
            if coordinated:
                s=alt
        t_seams=perf_counter()-start
        new=self.node_buffer(old)
        for i in self.old_support|s.keys():
            new[i]=self.ref[i]+s.get(i,zero)
        new[ids]=new_surface
        seen=self.old_support|s.keys()|self.surface
        moved_nodes=[i for i in seen if np.any(new[i]!=old[i])]
        self.planned_vertices=np.asarray(moved_nodes,dtype=int)
        self.planned=np.array(sorted({k for i in moved_nodes for k in self.stars[i]}),dtype=int)
        self.planned_nodes=new
        self.old_support={i for i in s if np.any(s[i]!=0)}
        self.stats=dict(candidate_blocks=len(candidates),seam_trial=int(trial),seam_accepted=int(coordinated),
                        new_moved_nodes=len(moved_nodes),candidate_seconds=t_candidates,seam_seconds=t_seams)
        return SimpleNamespace(velocity=self.node_velocity(new,old,self.planned_vertices),linear_result=LinearResult(np.empty(0),0.,0.,0))

    def node_buffer(self,old):
        return old.copy()

    def node_velocity(self,new,old,moved):
        return (new-old)/self.dt

    def advance(self,nodes,velocity,dt):
        self.moved_vertices=self.planned_vertices
        self.previous,self.moved=self.moved,self.planned
        self.history_cells=np.union1d(self.moved,self.previous)
        cells=self.top.cells[self.moved]
        jmin=1.
        if len(cells):
            jac=signed_determinants(self.planned_nodes,cells)/signed_determinants(nodes,cells)
            if not np.all(jac>0):
                raise ValueError("A cell was inverted")
            jmin=float(min(1.,jac.min()))
        return self.planned_nodes,jmin

    def geometry(self,top,nodes,order,physics):
        idx=self.moved
        last=self.last_context
        if not len(idx):
            return last
        ref=self.template
        c=copy(last)
        c.mesh=top.mesh(nodes)
        c.spaces=top.make_spaces(c.mesh)
        cells=top.cells[idx]
        back=self.ref_edges[idx]@np.linalg.inv(self.edge_matrices(nodes,cells))
        ratio=1/np.linalg.det(back)
        def replace(previous,updated):
            arr=previous.copy()
            arr[idx]=updated
            return arr
        def grad(g):
            return np.einsum("c...i,cij->c...j",g,back)
        def mix(R,values):
            return np.einsum("cij,cqj...->cqi...",R,values,optimize=True)
        c.area=replace(last.area,ref.area[idx]*ratio)
        c.weights=replace(last.weights,ref.weights[idx]*ratio[:,None])
        c.points=replace(last.points,np.einsum("qi,cid->cqd",c.barycentric,nodes[cells]))
        c.mesh_gradient=replace(last.mesh_gradient,grad(ref.mesh_gradient[idx]))
        c.fields={}
        R=c.spaces.potential.coeff[idx]@self.inv_coeff[idx]
        for name,attr in (("u","velocity"),("p","pressure"),("w","spin"),("m","magnetization"),("phi","potential")):
            old=last.field(name)
            field=copy(old)
            field.space=getattr(c.spaces,attr)
            g=grad(ref.field(name).gradient[idx])
            if name=="phi":
                field.basis=replace(old.basis,mix(R,ref.potential.basis[idx]))
                g=mix(R,g)
            field.gradient=replace(old.gradient,g)
            c.fields[name]=field
            setattr(c,attr,field)
        h=np.einsum("cai,cqkab,cbj->cqkij",back,ref.potential_hessian[idx],back,optimize=True)
        c.potential_hessian=replace(last.potential_hessian,mix(R,h))
        gu=c.velocity.gradient[idx]
        c.velocity_curl=replace(last.velocity_curl,gu[...,1,0]-gu[...,0,1])
        c.velocity_divergence=replace(last.velocity_divergence,gu[...,0,0]+gu[...,1,1])
        c.velocity_strain=replace(last.velocity_strain,0.5*(gu+gu.swapaxes(-1,-2)))
        self.last_context=c
        return c

    def history(self,ctx,olds,states,formula):
        # Cache each state's actual values at its own material quadrature points once.
        def values(c,s):
            return (c.velocity.value(s.u),c.spin.value(s.w),c.magnetization.value(s.m),c.potential.grad(s.phi))
        active={}
        for c,s in zip(olds,states):
            active[s.time]=self.samples[s.time] if s.time in self.samples else values(c,s)
        self.samples=active
        v=[active[s.time] for s in states]
        ext=formula.extrapolation
        ex=[sum(w*sample[j] for w,sample in zip(ext,v)) for j in range(3)]
        scales=[np.ones(len(ctx.area)) for _ in states]
        ids=self.history_cells
        for scale,old,ix in zip(scales,olds,(self.moved,ids)):
            scale[ix]=np.sqrt(old.area[ix]/ctx.area[ix])
        load=[]
        for j in range(4):
            total=sum(weight*sample[j]*sc.reshape((-1,)+(1,)*(sample[j].ndim-1))
                      for weight,sample,sc in zip(formula.history,v,scales))
            if j in (0,1):
                rho=ctx.coefficients[("rho","zeta")[j]]
                total*=rho.reshape((-1,)+(1,)*(total.ndim-1))
            load.append(total)
        if len(states)==1:
            av=states[0].a
        elif self.coordinate_velocity:
            # Algebraically identical to the three-coordinate formula, with exact zeros on stationary cells.
            av=(3*states[0].a-states[1].a)/2
        else:
            av=sum(w*s.a for w,s in zip(ext,states))
        aq=np.zeros_like(ex[0])
        ag=np.zeros((*aq.shape,2))
        aq[ids]=np.einsum("cqi,cid->cqd",ctx.mesh_basis[ids],av[ctx.mesh_dofs[ids]])
        ag[ids]=np.einsum("cqie,cid->cqde",ctx.mesh_gradient[ids],av[ctx.mesh_dofs[ids]])
        predictor=ExtrapolatedFields(*ex,ctx.magnetization.grad(sum(w*s.m for w,s in zip(ext,states))),
                                     aq,ag,sum(w*s.kappa for w,s in zip(ext,states)))
        return HistoryLoads(*load),predictor

    def potential(self,c,formula,p,physics):
        ids=self.history_cells
        def blocks(ctx,ix,mv,mg):
            sub=SimpleNamespace(potential=SimpleNamespace(gradient=ctx.potential.gradient[ix]),
                                weights=ctx.weights[ix],potential_hessian=ctx.potential_hessian[ix],
                                coefficients={"chi":ctx.coefficients["chi"][ix]},
                                assemble=lambda local,test,trial:local)
            return self.potential_full(sub,formula,SimpleNamespace(mesh_velocity=mv,mesh_velocity_gradient=mg),physics)
        if formula.alpha not in self.operator_cache:
            r=self.template
            g=r.potential.gradient
            weights=r.weights*(formula.alpha+(1+r.coefficients["chi"][:,None])/physics["varsigma"])
            ref_local=np.einsum("cq,cqik,cqjk->cij",weights,g,g)
            self.operator_cache[formula.alpha]=(r.assemble(ref_local,r.potential,r.potential),ref_local)
        base,ref_local=self.operator_cache[formula.alpha]
        # Static cells can still be deformed relative to the reference. Keep those non-reference contributions.
        ids=np.union1d(ids,self.off_reference)
        if not len(ids):
            return base
        diff=blocks(c,ids,p.mesh_velocity[ids],p.mesh_velocity_gradient[ids])-ref_local[ids]
        dofs=c.potential.dofs[ids]
        return base+assemble_matrix(diff,dofs,dofs,base.shape)

    def flow(self,c,formula,p):
        # Assemble the original element forms, separating the static and advective contributions.
        def constant_elements(ctx,ix):
            fields={}
            for key in ("velocity","pressure","spin"):
                f=getattr(ctx,key)
                fields[key]=SimpleNamespace(basis=f.basis[ix],gradient=f.gradient[ix],vector_valued=f.vector_valued)
            sub=SimpleNamespace(**fields,weights=ctx.weights[ix],
                coefficients={key:v[ix] for key,v in ctx.coefficients.items()},
                velocity_curl=ctx.velocity_curl[ix],velocity_divergence=ctx.velocity_divergence[ix],
                velocity_strain=ctx.velocity_strain[ix],transport=lambda *args:0.,
                assemble=lambda element,test,trial:element)
            sub.mass=lambda field,mat:AssemblyContext.mass(sub,field,mat)
            return vars(assemble_flow_operators(sub,formula,p))
        spaces={"velocity":(c.velocity,c.velocity),"spin":(c.spin,c.spin),
                "rotation_exchange":(c.velocity,c.spin),"divergence":(c.pressure,c.velocity)}
        if formula.alpha not in self.flow_cache:
            elements=constant_elements(self.template,slice(None))
            base={k:c.assemble(e,*spaces[k]) for k,e in elements.items()}
            self.flow_cache[formula.alpha]=(elements,base)
        ref,base=self.flow_cache[formula.alpha]
        mat=base.copy()
        ids=self.off_reference
        if len(ids):
            updated=constant_elements(c,ids)
            for k,e in updated.items():
                test,trial=spaces[k]
                mat[k]=base[k]+assemble_matrix(e-ref[k][ids],test.dofs[ids],trial.dofs[ids],base[k].shape)
        relative=p.relative_velocity
        mat["velocity"]=mat["velocity"]+c.transport(c.velocity,relative,c.coefficients["rho"])
        mat["spin"]=mat["spin"]+c.transport(c.spin,relative,c.coefficients["zeta"])
        return FlowOperators(**mat)

    def install(self,stack,step,validate=False):
        self.coordinate_velocity=getattr(self,"coordinate_velocity",True)
        def geometry(top,nodes,order,physics):
            self.off_reference=np.asarray(sorted({k for i in self.old_support for k in self.stars[i]}),dtype=int)
            c=self.geometry(top,nodes,order,physics)
            if validate:
                full=AssemblyContext(top,nodes,order,physics)
                for name in c.fields:
                    for key in ("basis","gradient"):
                        np.testing.assert_allclose(getattr(c.field(name),key),getattr(full.field(name),key),atol=2e-10,rtol=1e-10)
                np.testing.assert_allclose(c.potential_hessian,full.potential_hessian,atol=2e-9,rtol=1e-10)
                self.check_geometry(c,full)
            return c
        def potential(c,formula,p,physics):
            result=self.potential(c,formula,p,physics)
            if validate:
                original=self.potential_full(c,formula,p,physics)
                from scipy.sparse.linalg import norm
                assert norm(result-original)<1e-11*norm(original)
            return result
        def flow(c,formula,p):
            result=self.flow(c,formula,p)
            if validate:
                from scipy.sparse.linalg import norm
                original=assemble_flow_operators(c,formula,p)
                for k,v in vars(result).items():
                    assert norm(v-getattr(original,k))<1e-11*norm(getattr(original,k))
            return result
        def history(ctx,olds,states,formula):
            loads,p=self.history(ctx,olds,states,formula)
            if validate:
                from rosensweig.history import prepare_history
                other,p2=prepare_history(ctx,self.validation_contexts(olds,states),states,formula)
                for name in vars(loads):
                    np.testing.assert_allclose(getattr(loads,name),getattr(other,name),atol=1e-10)
                for name in vars(p2):
                    if self.coordinate_velocity and name.startswith("mesh_velocity"):
                        continue
                    np.testing.assert_allclose(getattr(p,name),getattr(p2,name),atol=1e-10)
                if len(states)==2 and self.coordinate_velocity:
                    v=(3*(ctx.mesh.node-states[0].nodes)-(states[0].nodes-states[1].nodes))/(2*self.dt)
                    np.testing.assert_allclose(p.mesh_velocity,ctx.grid_value(v),atol=1e-12)
            return loads,p
        for obj,key,val in ((self.top,"advance",self.advance),(step,"AssemblyContext",geometry),
                            (step,"prepare_history",history),(magnetic,"assemble_potential_operator",potential),
                            (coupled,"assemble_flow_operators",flow),
                            (step,"solve_mesh_velocity",self.motion)):
            stack.enter_context(patch.object(obj,key,val))

    def check_geometry(self,c,full):
        pass

    def validation_contexts(self,olds,states):
        return olds
