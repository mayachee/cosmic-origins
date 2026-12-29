"""Cross-check derivatives, potential, width and a jointly adjusted fit."""
from symmetry import *
def eig(theta,x):
    b=matrix(theta,x)
    return mp.eighe(b.H*b,eigvals_only=True)
def cw(theta,mu):
    r=eig(theta,X)
    return -mp.fsum(v*v*(mp.log(v/mu**2)-mp.mpf('1.5')) for v in r)*mp.mpf(D)**4/(32*mp.pi**2)
def energy(theta):
    c=cos(2*theta)
    return -D**4*L/(16*pi*pi)*quad(lambda s:s*np.log1p(L*s*(c-1)/poly(s))/L,0,np.inf,epsabs=1e-12,epsrel=1e-12)[0]
for theta in (.17,.43,.75,1.45,2.3):
    r,v=eig(theta,X),eig(0,X)
    for s in ('1e-6','.01','1','100'):
        s=mp.mpf(s)
        change=mp.fprod(s+i for i in r)-mp.fprod(s+i for i in v)
        predicted=2*mp.mpf(M1)*M2*mp.mpf(X)**2*mp.mpf(Y)**2*s*(mp.cos(2*theta)-1)/mp.mpf(D)**6
        assert abs(change/predicted-1)<mp.mpf('1e-36')
    for mu in (.05,1,30):
        assert abs((cw(theta,mu)-cw(0,mu))/energy(theta)-1)<1e-12
    assert abs(source(theta,X)[0]+source(-theta,X)[0])<1e-13
    assert abs(source(theta,X)[1]-source(-theta,X)[1])<1e-13
print('Determinant and eigenvalue potentials agree at 5 angles and 3 subtraction scales.')
print('Delta V from 0 to pi/4, GeV^4',float(cw(star,1)-cw(0,1)))
for f in [F0,.9*Fcrit,Fcrit*1.01,Fcrit*1.2,1e17]:
    def total(th):return (cos(th)-z0)**2+energy(th)/(m*f)**2
    from scipy.optimize import minimize_scalar
    opt=minimize_scalar(total,bounds=(0,pi/2),method='bounded',options={'xatol':1e-12})
    assert abs(opt.x-minimum(f))<2e-7
    print('Global angle, root and independent minimization in degrees',np.degrees(minimum(f)),np.degrees(opt.x))
# Fit X and F simultaneously so the leading two-body width also agrees.
def xf(th):
    return brentq(lambda x:source(th,x)[1]-1,.8*X,1.2*X,xtol=1e-9)
th=brentq(lambda q:source(q,xf(q))[0]-1,0,star,xtol=1e-14)
x=xf(th)
spectrum=[float(r) for r in eig(0,x)]
l=L*(x/X)**2
def deriv(c):
    def integrand(s):
        prod=(s+spectrum[0])*(s+spectrum[1])*(s+spectrum[2])*(s+spectrum[3])
        return s*s/(prod+l*s*(c-1))
    return D**4*l*quad(integrand,0,np.inf,epsrel=1e-12,epsabs=1e-12)[0]/(16*pi*pi)
f=sqrt(2*cos(th)*deriv(cos(2*th))/(m*m*(cos(th)-z0)))
assert f>sqrt(2*deriv(1)/(m*m*(1-z0)))
assert abs(source(th,x)[0]-1)<1e-12 and abs(source(th,x)[1]-1)<1e-12
print('Joint two-body fit F, X, angle in degrees',f,x,np.degrees(th))
print('Source ratio and relative coupling',source(th,x))
print('Loop mass at origin, GeV',2*sqrt(deriv(1))/f)
print('Angular displacement in GeV, F / reduced Planck',f*th,f/2.435e18)
print('PASS')
# Leading cosine form. Nonlinear harmonics are below displayed precision.
mass=sqrt(2*m*m-4*deriv(1)/f**2)*sin(th)
quartic=mass**2*(3*(cos(th)/sin(th))**2-4)/(6*f*f)
print('Local mass and quartic to leading harmonic accuracy',mass,quartic)
