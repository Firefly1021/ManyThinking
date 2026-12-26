"""Nonperiodic polynomial/Gauss weak prototype with wall-zero velocity.

Both time integrators use exactly the same spatial ODE. Magnetization values
are stored in square-root quadrature mass coordinates. This is not a sparse
finite-element implementation or a claim of spatial convergence.
"""
from types import SimpleNamespace
from numpy.polynomial import Polynomial, Legendre
import numpy as np
from response_core import advance_response
from check_transport_magnetostatics import physical_parameters, reaction


class PointwiseInverse:
    def __init__(self, rate, shift, rates):
        r11,r12,r22=rates
        aa,dd=rate+shift+r11,rate+shift+r22
        determinant=aa*dd-r12*r12
        self.aa,self.ab,self.dd=dd/determinant,-r12/determinant,aa/determinant
        self.size=len(r11)

    def __matmul__(self, value):
        aa,ab,dd=self.aa,self.ab,self.dd
        if value.ndim==2:
            aa,ab,dd=aa[:,None],ab[:,None],dd[:,None]
        v1,v2=value[:self.size],value[self.size:]
        return np.concatenate([aa*v1+ab*v2,ab*v1+dd*v2],axis=0)


class BoundedModel:
    def __init__(self,n=7,velocity_degree=2,potential_degree=5,params=None):
        self.n=n
        self.cells=n*n
        self.params=physical_parameters() if params is None else dict(params)
        q,w=np.polynomial.legendre.leggauss(n)
        nodes,weights=(q+1)/2,w/2
        xx,yy=np.meshgrid(nodes,nodes)
        self.x,self.y=xx.ravel(),yy.ravel()
        self.mass=np.outer(weights,weights).ravel()
        self.root=np.sqrt(self.mass)
        self.velocity_degree=velocity_degree
        self.potential_degree=potential_degree
        self.modes=[(i,d-i) for d in range(velocity_degree+1) for i in range(d+1)]
        self.leg=[Legendre.basis(i,domain=[0,1]).convert(kind=Polynomial)
                  for i in range(max(velocity_degree,potential_degree)+1)]
        raw,gradient=self.raw_velocity(self.x,self.y)
        gram=np.einsum('cnv,n,cnw->vw',raw,self.mass,raw)
        eig,vec=np.linalg.eigh(gram)
        if np.min(eig)<=0:
            raise ValueError('Velocity basis lost rank')
        self.whiten=(vec/np.sqrt(eig)) @ vec.T
        self.velocity=np.einsum('cnv,vw->cnw',raw,self.whiten)
        self.gradient=np.einsum('cdnv,vw->cdnw',gradient,self.whiten)
        self.nv=len(self.modes)
        self.dimension=self.nv+2*self.cells
        self.stiffness=np.einsum('cdnv,n,cdnw->vw',self.gradient,self.mass,self.gradient)
        self.curl=self.gradient[1,0]-self.gradient[0,1]
        gx=[]
        for degree in range(1,potential_degree+1):
            for i in range(degree+1):
                j=degree-i
                first=self.leg[i].deriv()(self.x)*self.leg[j](self.y)
                second=self.leg[i](self.x)*self.leg[j].deriv()(self.y)
                gx.append(np.concatenate([self.root*first,self.root*second]))
        self.potential_gradient=np.stack(gx,axis=1)
        self.gradient_basis,_=np.linalg.qr(self.potential_gradient,mode='reduced')
        self.projector=self.gradient_basis @ self.gradient_basis.T
        self.npotential=self.gradient_basis.shape[1]
        # Collocation derivatives for the polynomial interpolant at Gauss nodes.
        bary=np.array([1/np.prod(nodes[i]-np.delete(nodes,i)) for i in range(n)])
        d=np.empty((n,n))
        for i in range(n):
            for j in range(n):
                if i!=j:
                    d[i,j]=bary[j]/(bary[i]*(nodes[i]-nodes[j]))
            d[i,i]=-np.sum(d[i,np.arange(n)!=i])
        dx,dy=np.kron(np.eye(n),d),np.kron(d,np.eye(n))
        adv=(self.velocity[0].T[:,:,None]*dx[None,:,:]
             +self.velocity[1].T[:,:,None]*dy[None,:,:])
        adv=self.root[None,:,None]*adv/self.root[None,None,:]
        self.transports=.5*(adv-adv.transpose(0,2,1))
        skew_products=(-self.velocity[0,:, :,None]*self.velocity[1,:,None,:]
                       +self.velocity[1,:,:,None]*self.velocity[0,:,None,:])
        self.velocity_spins=np.einsum('n,nj,nil->jil',self.mass,self.curl,skew_products)
        self.reset_counts()

    def reset_counts(self):
        self.counts={'rhs_evaluations':0,'jacobian_evaluations':0,'magnetic_response_applications':0}

    def raw_velocity(self,x,y):
        base=Polynomial([0,0,1,-2,1])
        fields,gradients=[],[]
        for i,j in self.modes:
            f,g=base*self.leg[i],base*self.leg[j]
            fields.append(np.array([f(x)*g.deriv()(y),-f.deriv()(x)*g(y)]))
            gradients.append(np.array([[f.deriv()(x)*g.deriv()(y),f(x)*g.deriv(2)(y)],
                                       [-f.deriv(2)(x)*g(y),-f.deriv()(x)*g.deriv()(y)]]))
        return np.stack(fields,axis=-1),np.stack(gradients,axis=-1)

    def project(self,m):
        self.counts['magnetic_response_applications']+=1
        return self.gradient_basis @ (self.gradient_basis.T @ m)

    def background(self,t):
        p=self.params
        return np.array([np.full(self.cells,p['field_amplitude']*np.cos(p['field_frequency']*t)),
                         np.full(self.cells,p['field_amplitude']*np.sin(p['field_frequency']*t))])

    def magnetic_field(self,t,m,pm=None):
        if pm is None:
            pm=self.project(m)
        return self.background(t)-pm.reshape(2,self.cells)/self.root

    def initial(self):
        a=np.array([.15+.05*np.cos(np.pi*self.x)+.02*np.sin(np.pi*self.y),
                    .08+.04*np.sin(np.pi*(self.x-self.y))])
        return np.concatenate([np.linspace(-.002,.002,self.nv),(a*self.root).reshape(-1)])

    def force(self,b):
        g=self.gradient
        off=g[0,1]+g[1,0]
        return np.hstack([-(self.root[:,None]*(b[0,:,None]*g[0,0]+.5*b[1,:,None]*off)).T,
                          -(self.root[:,None]*(b[1,:,None]*g[1,1]+.5*b[0,:,None]*off)).T])

    def known_force(self,b):
        g=self.gradient
        return -np.einsum('n,nv->v',self.mass,
            b[0,:,None]**2*g[0,0]+b[0,:,None]*b[1,:,None]*(g[0,1]+g[1,0])
            +b[1,:,None]**2*g[1,1])

    def coupling(self,a):
        return np.vstack([.5*self.root[:,None]*a[1,:,None]*self.curl,
                          -.5*self.root[:,None]*a[0,:,None]*self.curl])

    def transport(self,u):
        return np.einsum('j,jab->ab',u,self.transports)

    def rates_source(self,b):
        rates,source=reaction(SimpleNamespace(cells=self.cells),b.reshape(-1),self.params)
        return rates,(source.reshape(2,self.cells)*self.root).reshape(-1)

    def operators(self,prediction,b):
        a=prediction[self.nv:].reshape(2,self.cells)/self.root
        shift=float((np.max(np.linalg.norm(b,axis=0))
                     +np.max(np.linalg.norm(a,axis=0))/np.sqrt(2))**2/self.params['viscosity'])
        velocity=self.params['viscosity']*self.stiffness+np.einsum('j,jil->il',prediction[:self.nv],self.velocity_spins)
        return self.force(b),self.coupling(a),velocity,self.transport(prediction[:self.nv]),shift,self.known_force(b)

    def rhs(self,t,state):
        self.counts['rhs_evaluations']+=1
        u,m=state[:self.nv],state[self.nv:].reshape(2,self.cells)
        physical=m/self.root
        b=self.magnetic_field(t,m.reshape(-1))
        # Nonlinear stress assembled directly, not through the frozen algorithm.
        s11=physical[0]*b[0]+b[0]**2
        s22=physical[1]*b[1]+b[1]**2
        s12=.5*(physical[0]*b[1]+physical[1]*b[0])+b[0]*b[1]
        grad=self.gradient
        stress=-np.einsum('n,nv->v',self.mass,
            s11[:,None]*grad[0,0]+s12[:,None]*(grad[0,1]+grad[1,0])+s22[:,None]*grad[1,1])
        spin=np.einsum('j,jil->il',u,self.velocity_spins)
        du=-self.params['viscosity']*self.stiffness @ u-spin @ u+stress
        transport=self.transport(u)
        rates,source=self.rates_source(b)
        r11,r12,r22=rates
        omega=self.curl @ u
        dm=-(transport @ m.T).T
        dm+=.5*np.array([-omega*m[1],omega*m[0]])
        dm-=np.array([r11*m[0]+r12*m[1],r12*m[0]+r22*m[1]])
        return np.concatenate([du,dm.reshape(-1)+source])

    def jacobian(self,t,state):
        self.counts['jacobian_evaluations']+=1
        p=self.params
        u=state[:self.nv]
        m=state[self.nv:].reshape(2,self.cells)
        a=m/self.root
        b=self.magnetic_field(t,m.reshape(-1))
        spin=np.einsum('j,jil->il',u,self.velocity_spins)
        juu=-p['viscosity']*self.stiffness-spin-np.einsum('jil,l->ij',self.velocity_spins,u)
        jum=self.force(b)-self.force(a+2*b) @ self.projector
        transport=self.transport(u)
        omega=self.curl @ u
        rates,_=self.rates_source(b)
        r11,r12,r22=rates
        jmm=np.block([[-transport-np.diag(r11),np.diag(-.5*omega-r12)],
                      [np.diag(.5*omega-r12),-transport-np.diag(r22)]])
        # Derivative of -R(b)m+s(b) with respect to the local field b.
        radius2=np.sum(b*b,axis=0)+p['regularization']**2
        radius=np.sqrt(radius2)
        bm=np.sum(b*a,axis=0)
        delta=p['parallel_rate']-p['perpendicular_rate']
        identity=np.eye(2)[None,:,:]
        bp,ap=b.T,a.T
        derivative_rm=delta*((bm[:,None,None]*identity+bp[:,:,None]*ap[:,None,:])/radius2[:,None,None]
            -2*bm[:,None,None]*bp[:,:,None]*bp[:,None,:]/radius2[:,None,None]**2)
        factor=p['parallel_rate']*p['chi0']/(1+radius/p['saturation_scale'])
        gradient_factor=-p['parallel_rate']*p['chi0']/(p['saturation_scale']*radius*(1+radius/p['saturation_scale'])**2)
        derivative_source=factor[:,None,None]*identity+gradient_factor[:,None,None]*bp[:,:,None]*bp[:,None,:]
        local=derivative_source-derivative_rm
        derivative_b=np.block([[np.diag(local[:,0,0]),np.diag(local[:,0,1])],
                               [np.diag(local[:,1,0]),np.diag(local[:,1,1])]])
        jmm-=derivative_b @ self.projector
        jmu=-np.einsum('jab,cb->caj',self.transports,m).reshape(2*self.cells,self.nv)
        jmu+=np.vstack([-.5*m[1,:,None]*self.curl,.5*m[0,:,None]*self.curl])
        return np.block([[juu,jum],[jmu,jmm]])

    def constraint_residual(self,t,state,pm):
        m=state[self.nv:]
        b=self.magnetic_field(t,m,pm)
        defect=m+(b*self.root).reshape(-1)-(self.background(t)*self.root).reshape(-1)
        return float(np.linalg.norm(self.gradient_basis.T @ defect))

    def boundary_checks(self):
        samples=np.linspace(0,1,21)
        x=np.concatenate([np.zeros_like(samples),np.ones_like(samples),samples,samples])
        y=np.concatenate([samples,samples,np.zeros_like(samples),np.ones_like(samples)])
        raw,_=self.raw_velocity(x,y)
        wall=np.einsum('cnv,vw->cnw',raw,self.whiten)
        return {'max_basis_wall_trace':float(np.max(np.abs(wall))),
                'max_basis_divergence':float(np.max(np.abs(self.gradient[0,0]+self.gradient[1,1]))),
                'velocity_mass_orthogonality_residual':float(np.linalg.norm(
                    np.einsum('cnv,n,cnw->vw',self.velocity,self.mass,self.velocity)-np.eye(self.nv))),
                'magnetic_projector_idempotence_residual':float(np.linalg.norm(self.projector @ self.projector-self.projector))}


def run_candidate(model,steps,total_time=.5,diagnostics=True):
    dt=total_time/steps
    model.reset_counts()
    state=model.initial()
    previous=None
    pm=model.project(state[model.nv:])
    pm_previous=None
    nc,nv=model.cells,model.nv
    result={'steps':steps,'transport_factorizations':0,'transport_matrix_rhs_columns':0,
            'velocity_solves':0,'local_response_blocks_per_solve':nc,
            'new_magnetic_constraint_applications':0,'max_stage_energy_identity_residual':0.,
            'max_transport_energy_residual':0.,'max_weak_energy_inequality_violation':0.,
            'max_magnetic_constraint_residual':0.,'max_shift':0.,'min_velocity_schur_symmetric_eigenvalue':float('inf')}
    for j in range(steps):
        prediction=state if previous is None else 1.5*state-.5*previous
        pa=pm if previous is None else 1.5*pm-.5*pm_previous
        b=model.magnetic_field((j+.5)*dt,prediction[nv:],pa)
        F,C,V,T,shift,g=model.operators(prediction,b)
        rates,source=model.rates_source(b)
        half=np.linalg.solve(np.eye(nc)+dt*T/4,np.eye(nc)-dt*T/4)
        result['transport_factorizations']+=1
        result['transport_matrix_rhs_columns']+=nc
        mi=(half @ state[nv:].reshape(2,nc).T).T.reshape(-1)
        backward=previous is None
        inverse=PointwiseInverse((1 if backward else 2)/dt,shift,rates)
        U,M,uo,mo,S=advance_response(state[:nv],mi,prediction[:nv],prediction[nv:],
            V,F,C,inverse,shift,source,dt,backward,velocity_source=g)
        result['velocity_solves']+=1
        mn=(half @ mo.reshape(2,nc).T).T.reshape(-1)
        new=np.concatenate([uo,mn])
        pn=model.project(mn)
        result['new_magnetic_constraint_applications']+=1
        if diagnostics:
            zin=np.concatenate([state[:nv],mi])
            zmid=np.concatenate([U,M])
            zout=np.concatenate([uo,mo])
            r11,r12,r22=rates
            m1,m2=M.reshape(2,nc)
            RM=np.concatenate([r11*m1+r12*m2,r12*m1+r22*m2])
            az=np.concatenate([V @ U-F @ M,C @ U+RM])+shift*zmid
            work=shift*prediction+np.concatenate([g,source])
            increment=.5*(zout @ zout-zin @ zin)
            numerical=.5*np.linalg.norm(zout-zin)**2 if backward else 0.
            identity=abs(increment+numerical-dt*((work-az) @ zmid))
            nu,rmin=model.params['viscosity'],min(model.params['parallel_rate'],model.params['perpendicular_rate'])
            weak_rhs=dt*(shift*.5*(prediction @ prediction)+np.sum(model.mass*np.sum(b*b,axis=0)**2)/nu
                         +(source @ source)/(2*rmin))
            weak_lhs=increment+numerical+dt*(nu*.25*(U @ model.stiffness @ U)+rmin*.5*(M @ M))
            result['max_stage_energy_identity_residual']=max(result['max_stage_energy_identity_residual'],float(identity))
            result['max_weak_energy_inequality_violation']=max(result['max_weak_energy_inequality_violation'],float(weak_lhs-weak_rhs))
            result['max_transport_energy_residual']=max(result['max_transport_energy_residual'],
                float(abs(mi @ mi-state[nv:] @ state[nv:])),float(abs(mn @ mn-mo @ mo)))
            result['max_magnetic_constraint_residual']=max(result['max_magnetic_constraint_residual'],
                model.constraint_residual((j+1)*dt,new,pn))
            result['min_velocity_schur_symmetric_eigenvalue']=min(result['min_velocity_schur_symmetric_eigenvalue'],
                float(np.min(np.linalg.eigvalsh((S+S.T)/2))))
            result['max_shift']=max(result['max_shift'],shift)
        previous,state=state,new
        pm_previous,pm=pm,pn
    if not diagnostics:
        for key in list(result):
            if key.startswith(('max_','min_')):
                del result[key]
    result.update(model.counts)
    return state,result


def run_monolithic_midpoint(model,steps,total_time=.5,diagnostics=True):
    model.reset_counts()
    dt=total_time/steps
    state=model.initial()
    result={'steps':steps,'newton_linear_solves':0,'max_newton_iterations':0,
            'max_midpoint_equation_residual':0.,'max_magnetic_constraint_residual':0.}
    for j in range(steps):
        t=(j+.5)*dt
        middle=state.copy()
        for iteration in range(12):
            value=middle-state-.5*dt*model.rhs(t,middle)
            if np.linalg.norm(value)<2e-13:
                break
            jac=np.eye(model.dimension)-.5*dt*model.jacobian(t,middle)
            correction=np.linalg.solve(jac,-value)
            # Small smooth tests converge without line searches; keep failures explicit.
            middle+=correction
            result['newton_linear_solves']+=1
        else:
            raise RuntimeError('Coupled midpoint Newton failed')
        state=2*middle-state
        result['max_newton_iterations']=max(result['max_newton_iterations'],iteration)
        if diagnostics:
            result['max_midpoint_equation_residual']=max(result['max_midpoint_equation_residual'],float(np.linalg.norm(value)))
            pm=model.project(state[model.nv:])
            result['max_magnetic_constraint_residual']=max(result['max_magnetic_constraint_residual'],
                model.constraint_residual((j+1)*dt,state,pm))
    if not diagnostics:
        for key in list(result):
            if key.startswith('max_') and key!='max_newton_iterations':
                del result[key]
    result.update(model.counts)
    return state,result


def reference(model,steps,total_time=.5):
    dt=total_time/steps
    state=model.initial()
    for j in range(steps):
        t=j*dt
        k1=model.rhs(t,state)
        k2=model.rhs(t+dt/2,state+dt*k1/2)
        k3=model.rhs(t+dt/2,state+dt*k2/2)
        k4=model.rhs(t+dt,state+dt*k3)
        state+=dt*(k1+2*k2+2*k3+k4)/6
    return state
