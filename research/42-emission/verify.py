"""Recompute phase space, analytic maxima and free-streaming peak."""
from test_source import *
from scipy.optimize import brentq
from scipy.integrate import dblquad

def integral(weight):
    return dblquad(lambda x,y:x*weight(y),0,1,lambda y:1-y,lambda y:1,epsabs=1e-12)[0]
norm=integral(lambda y:1)
share=integral(lambda y:y/2)/norm
inverse=integral(lambda y:2/y)/norm
print('Phase integral, mean E_S/M1, mean M1/E_S',norm,share,inverse)
assert np.allclose([norm,share,inverse],[1/3,zbar,inv],rtol=1e-12,atol=1e-13)
def corrected(f,t):
    _,_,B,F=values(f,t)
    return F/(1-zbar*B)**.75
def maximum(f):
    k=zbar/(1+(f/K)**2)
    q=2/(2-.5*k+sqrt((2-.5*k)**2-2*k))
    return corrected(f,np.arcsin(sqrt(q)))
for f in np.geomspace(10,1e14,101):
    for fun,ans in [(lambda t: values(f,t)[-1],cap(f)),(lambda t: corrected(f,t),maximum(f))]:
        opt=minimize_scalar(lambda t:-fun(t)/cap(f),bounds=(0,pi/2),method='bounded')
        assert abs(-opt.fun*cap(f)/ans-1)<1e-10
    for t in np.linspace(0,pi/2,11):
        x,y,B,F=values(f,t)
        assert abs(x*x+y*y+B-1)<2e-15
        # Original interference formula in the rephased mass basis.
        theta=np.arctan2(y,x)
        source=eps0*np.sin(-2*theta)*(x*x+y*y)
        assert abs(F+source/need)<1e-14
fcor=brentq(lambda f:maximum(f)-1,1e10,1e11)
print('f0 cap, fixed yield and corrected entropy',cap(f0),maximum(f0))
print('f crossing, fixed and corrected',fcrit,fcor)
print('large f fit, fixed and corrected',values(f1,fit(f1))[-1],corrected(f1,fit(f1)))
# Integrate the physical moment in u, without using its comoving solution.
def rhs(u,v):
    a,Y,j=v
    h=bg.HI/Gamma*sqrt(exp(-u)/a**3+Y/a**4)
    return a*h,a*exp(-u),exp(-u)/a**3-2*h*j
s=solve_ivp(rhs,(0,50),(1,0,0),method='DOP853',rtol=1e-11,atol=1e-16,dense_output=True)
assert s.success
def J(u):return inv*bg.rhoi/M1**2*s.sol(u)[2]
lookup=np.loadtxt(out/'injection.csv',delimiter=',',skiprows=1)
assert np.allclose(lookup[1:,3],J(lookup[1:,1]),rtol=1e-6,atol=1e-5)
peak=-minimize_scalar(lambda z:-J(exp(z)),bounds=(-30,0),method='bounded').fun
# Independent analytic short-time limit, a close to matter domination.
a=(4/3)**2
short=inv*bg.rhoi/M1**2*2*Gamma/bg.HI*(sqrt(a)-1)/a**2
print('J peak direct and early matter-dominated estimate',peak,short)
assert abs(peak/short-1)<1e-4
assert abs(peak/solve()[0]-1)<1e-7
print('PASS. Phase space, source normalization, extrema and radiation moments.')
