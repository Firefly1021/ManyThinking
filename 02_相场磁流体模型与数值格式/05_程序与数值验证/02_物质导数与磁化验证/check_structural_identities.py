"""Independent algebra checks of the supplied model, not a time integrator."""
from pathlib import Path
import json
import numpy as np

ROOT=Path(__file__).resolve().parent
rng=np.random.default_rng(20261023)

def theta(phi):
    c=np.clip(phi,0.,1.)
    return c*c*(3-2*c)

def response(phi,h,chi,Hs,delta):
    return theta(phi)*chi*Hs*h/(Hs+np.sqrt(h@h+delta*delta))

jac_errors=[]; spectral_errors=[]; lipschitz_ratios=[]
for _ in range(600):
    phi=rng.uniform(-.4,1.4)
    chi,Hs,delta=np.exp(rng.uniform(-2.,2.,3))
    h=rng.normal(size=3)*10**rng.uniform(-3.,2.)
    q=np.sqrt(h@h+delta*delta)
    a=theta(phi)*chi*Hs
    J=a*(np.eye(3)/(Hs+q)-np.outer(h,h)/(q*(Hs+q)**2))
    eigen_expected=np.array([a*(Hs+delta*delta/q)/(Hs+q)**2,
                             a/(Hs+q),a/(Hs+q)])
    ev=np.linalg.eigvalsh(J)
    spectral_errors.append(float(np.max(np.abs(ev-eigen_expected))))
    L=chi*Hs/(Hs+delta)
    assert ev.min()>=-1e-12 and ev.max()<=L+1e-12
    step=1e-5*max(1.,np.linalg.norm(h))
    # Fourth order finite differences applied to the original response formula.
    numeric=np.column_stack([
        (-response(phi,h+2*step*e,chi,Hs,delta)
          +8*response(phi,h+step*e,chi,Hs,delta)
          -8*response(phi,h-step*e,chi,Hs,delta)
          +response(phi,h-2*step*e,chi,Hs,delta))/(12*step)
        for e in np.eye(3)])
    err=np.linalg.norm(J-numeric)/max(1.,np.linalg.norm(J))
    jac_errors.append(float(err))
    assert err<2e-8,err
    phi2=rng.uniform(-.4,1.4)
    h2=rng.normal(size=3)*10**rng.uniform(-3.,2.)
    change=np.linalg.norm(response(phi,h,chi,Hs,delta)-response(phi2,h2,chi,Hs,delta))
    upper=L*np.linalg.norm(h-h2)+1.5*chi*Hs*abs(phi-phi2)
    lipschitz_ratios.append(float(change/upper))
    assert change<=upper+1e-11

# Direct strong forces versus the transport pairing; no demagnetizing
# constraint is imposed. The second case has nonzero curl of applied field.
nodes,weights=np.polynomial.legendre.leggauss(12)
points=(nodes+1)/2; weights=weights/2
X,Y=np.meshgrid(points,points,indexing='ij')
mass=weights[:,None]*weights[None,:]
# Exact polynomial differentiation on the Gauss grid, to roundoff.
bary=np.array([1/np.prod(points[i]-np.delete(points,i)) for i in range(len(points))])
D=np.zeros((len(points),len(points)))
for i in range(len(points)):
    for j in range(len(points)):
        if i!=j: D[i,j]=bary[j]/(bary[i]*(points[i]-points[j]))
    D[i,i]=-D[i].sum()
def dx(f): return D@f
def dy(f): return f@D.T
def grad(f): return np.stack([dx(f),dy(f),np.zeros_like(f)])
def curl(v): return np.stack([dy(v[2]),-dx(v[2]),dx(v[1])-dy(v[0])])
def cross(a,b): return np.cross(a,b,axisa=0,axisb=0,axisc=0)
def dot(a,b): return np.sum(a*b,axis=0)
def directional(v,a): return np.stack([v[0]*dx(f)+v[1]*dy(f) for f in a])
def integrate(f): return float(np.sum(mass*f))
psi=X**2*(1-X)**2*Y**2*(1-Y)**2*(1+X+2*Y)
v=np.stack([dy(psi),-dx(psi),np.zeros_like(X)])
m=np.stack([1+X+X*Y+2*Y*Y,-.3+X*X-Y+X*Y,np.zeros_like(X)])
potential=X*X*Y+2*X*Y*Y+X
phi=.5+X*X-.4*Y+X*Y
W=X**3-2*Y*Y+X*Y+1
mu=1.4
pairings=[]
for alpha in (0,.7):
    ha=np.stack([-alpha*Y,alpha*X,np.zeros_like(X)])
    h=grad(potential)+ha
    transport=directional(v,m)-cross(curl(v),m)/2
    force=directional(m,h)+curl(cross(m,h))/2
    lhs=integrate(dot(-phi*grad(W)+mu*force,v))
    ordinary=integrate(W*dot(v,grad(phi))-mu*dot(h,transport))
    correction=integrate(-mu*dot(cross(m,curl(ha)),v))
    residual=lhs-ordinary-correction
    assert abs(residual)<2e-12
    if alpha!=0:
        assert abs(correction)>1e-6
    pairings.append(dict(applied_field_curl_z=float(2*alpha),
        strong_force_pairing=lhs,adjoint_without_correction=ordinary,
        applied_curl_correction=correction,residual=residual))

result=dict(scope='Pointwise derivative and continuous weak-identity checks only; '
                  'no time scheme, PDE stability, or novelty claim.',
    saturation=dict(samples=600,maximum_normalized_jacobian_error=max(jac_errors),
        maximum_eigenvalue_formula_error=max(spectral_errors),
        maximum_joint_lipschitz_ratio=max(lipschitz_ratios)),
    whole_system_force_pairings=pairings)
(ROOT/'structural-identities-checks.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
print(json.dumps(result,indent=2))
