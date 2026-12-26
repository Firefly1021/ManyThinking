"""Nonperiodic no-slip weak response-stage verification on the unit square.

Polynomial divergence-free velocity functions vanish on every wall. Magnetic
response is quadrature-local; a polynomial Neumann potential provides a weak
constraint solve. This is a frozen-stage check, not a full PDE convergence test.
"""
from pathlib import Path
from types import SimpleNamespace
from numpy.polynomial import Polynomial
import numpy as np
import json
from response_core import advance_response
from check_transport_magnetostatics import reaction,local_inverse,physical_parameters


def check(n):
    nodes,weights=np.polynomial.legendre.leggauss(n)
    nodes,weights=(nodes+1)/2,weights/2
    x,y=np.meshgrid(nodes,nodes)
    x,y=x.ravel(),y.ravel()
    mass=np.outer(weights,weights).ravel()
    root=np.sqrt(mass)
    nc=n*n
    degrees=((0,0),(1,0),(0,1),(1,1),(2,0),(0,2))
    base=Polynomial([0,0,1,-2,1])
    def values(x,y):
        fields,gradients=[],[]
        for i,j in degrees:
            f=base*Polynomial([0]*i+[1])
            g=base*Polynomial([0]*j+[1])
            fields.append(np.array([f(x)*g.deriv()(y),-f.deriv()(x)*g(y)]))
            gradients.append(np.array([[f.deriv()(x)*g.deriv()(y),f(x)*g.deriv(2)(y)],
                                        [-f.deriv(2)(x)*g(y),-f.deriv()(x)*g.deriv()(y)]]))
        return np.stack(fields,axis=-1),np.stack(gradients,axis=-1)
    raw,grad=values(x,y)
    gram=np.einsum('cnv,n,cnw->vw',raw,mass,raw)
    ev,vec=np.linalg.eigh(gram)
    transform=(vec/np.sqrt(ev)) @ vec.T
    velocity=np.einsum('cnv,vw->cnw',raw,transform)
    grad=np.einsum('cdnv,vw->cdnw',grad,transform)
    nv=len(degrees)
    points=np.linspace(0,1,19)
    bx=np.concatenate([np.zeros_like(points),np.ones_like(points),points,points])
    by=np.concatenate([points,points,np.zeros_like(points),np.ones_like(points)])
    wall,_=values(bx,by)
    trace=float(np.max(np.abs(np.einsum('cnv,vw->cnw',wall,transform))))
    divergence=float(np.max(np.abs(grad[0,0]+grad[1,1])))
    assert trace<1e-10 and divergence<1e-10
    # Neumann potential test space: all nonconstant monomials of degree <=3.
    gradients=[]
    for degree in range(1,4):
        for i in range(degree+1):
            j=degree-i
            gx=i*x**max(0,i-1)*y**j
            gy=j*x**i*y**max(0,j-1)
            gradients.append(np.concatenate([root*gx,root*gy]))
    G=np.stack(gradients,axis=1)
    projector=G @ np.linalg.solve(G.T @ G,G.T)
    a=np.array([0.15+0.05*np.cos(np.pi*x)+0.02*np.sin(np.pi*y),
                0.08+0.04*np.sin(np.pi*(x-y))])
    an=(a*root).reshape(-1)
    background=np.array([np.full(nc,.4),np.full(nc,.1)])
    bn=(background*root).reshape(-1)-projector @ an
    b=bn.reshape(2,nc)/root
    magnetic_residual=float(np.linalg.norm(G.T @ (an+bn-(background*root).reshape(-1))))
    av,bv=np.max(np.linalg.norm(a,axis=0)),np.max(np.linalg.norm(b,axis=0))
    params=physical_parameters()
    nu=params['viscosity']
    shift=float((bv+av/np.sqrt(2))**2/nu)
    off=grad[0,1]+grad[1,0]
    F=np.hstack([-(root[:,None]*(b[0,:,None]*grad[0,0]+.5*b[1,:,None]*off)).T,
                 -(root[:,None]*(b[1,:,None]*grad[1,1]+.5*b[0,:,None]*off)).T])
    curl=grad[1,0]-grad[0,1]
    C=np.vstack([.5*root[:,None]*a[1,:,None]*curl,
                 -.5*root[:,None]*a[0,:,None]*curl])
    stiffness=np.einsum('cdnv,n,cdnw->vw',grad,mass,grad)
    V=nu*stiffness
    known=-np.einsum('n,nv->v',mass,
        b[0,:,None]**2*grad[0,0]+b[0,:,None]*b[1,:,None]*off+b[1,:,None]**2*grad[1,1])
    grid=SimpleNamespace(cells=nc)
    rates,source=reaction(grid,b.reshape(-1),params)
    r11,r12,r22=rates
    R=np.block([[np.diag(r11),np.diag(r12)],[np.diag(r12),np.diag(r22)]])
    A=np.block([[V,-F],[C,R]])+shift*np.eye(nv+2*nc)
    lower=np.block([[.5*nu*stiffness,np.zeros_like(F)],[np.zeros_like(C),R]])+.5*shift*np.eye(len(A))
    margin=float(np.min(np.linalg.eigvalsh((A+A.T)/2-lower)))
    dt=.4
    uin=np.linspace(-.003,.003,nv)
    qin=an
    qinv=local_inverse(grid,2/dt,shift,rates)
    weighted_source=(source.reshape(2,nc)*root).reshape(-1)
    U,M,uo,mo,S=advance_response(uin,qin,uin,qin,V,F,C,qinv,shift,weighted_source,dt,
                                velocity_source=known)
    zin=np.concatenate([uin,qin])
    work=shift*zin+np.concatenate([known,weighted_source])
    mono=np.linalg.solve((2/dt)*np.eye(len(A))+A,(2/dt)*zin+work)
    middle=np.concatenate([U,M])
    zout=np.concatenate([uo,mo])
    equivalence=float(np.linalg.norm(middle-mono))
    energy=float(abs(.5*(zout @ zout-zin @ zin)-dt*((work-A @ middle) @ middle)))
    assert margin>-1e-9 and magnetic_residual<1e-10
    assert equivalence<1e-10 and energy<1e-10
    return {'quadrature_nodes_per_direction':n,'boundary_type':'unit-square no-slip; weak Neumann magnetic response',
            'max_velocity_wall_trace':trace,'max_velocity_divergence':divergence,
            'magnetic_weak_constraint_residual':magnetic_residual,
            'magnetic_response_operator_norm':float(np.linalg.norm(projector,2)),
            'coercivity_margin':margin,'local_elimination_vs_monolithic_residual':equivalence,
            'energy_identity_residual':energy,
            'velocity_schur_symmetric_min':float(np.min(np.linalg.eigvalsh((S+S.T)/2)))}


if __name__=='__main__':
    result={'scope':'Nonperiodic frozen weak response-stage checks; no full time/spatial convergence claim.',
            'checks':[check(n) for n in (5,7,9)]}
    Path(__file__).with_name('boundary-weak-form-checks.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps(result,indent=2))
