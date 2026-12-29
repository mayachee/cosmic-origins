"""Independent checks of thermal history, fluctuation amplitude and memory."""
from heat import *
from modes import variance
from scipy.integrate import quad
import mpmath as mp
def integrated(xi):
    # Time variable is log(scale factor), not the original time grid.
    def rhs(n,state):
        x,y,u,a=state
        h=bg.HI*sqrt(x*exp(-3*n)+y*exp(-4*n))
        temp=(bg.rhoi*max(0.,y)/bg.C)**.25*exp(-n)
        loss=gamma*x/h
        return [-loss,exp(n)*loss,gamma/h,loss*sqrt(max(0.,1-(temp*xi/Tc)**2))]
    sol=solve_ivp(rhs,(0,11),[1.,0.,0.,0.],rtol=1e-10,atol=1e-14,method='DOP853',max_step=.02)
    assert sol.success and abs(sol.y[0,-1])<1e-12
    return sol.y[3,-1]
for xi in (Tc/Tmax,1e-5,threshold,1e-4):
    diff=abs(keep(xi)-integrated(xi))
    print('Thermal ratio, absolute integration discrepancy',xi,diff)
    assert diff<2e-5
xr=brentq(lambda x:integrated(x)*rel-1,3.e-5,1.e-4,xtol=1.e-15)
print('Independent limiting temperature ratio',xr)
assert abs(xr/threshold-1)<1e-5
# Ignore all details of the first .01 lifetimes. Even an uninterrupted full bias
# there and after u=50 can only generate this much.
u0=.01
frac=-expm1(-u0)+exp(-50)
out=rel*frac
print('Before u=.01 or after 50, maximal fraction of target',out)
print('Upper estimates on absolute net yields, B then D',out*bg.YB,frac*yN*bias)
assert np.min(T[u>=.009])>1000*Tc
# Higher temperature throughout the interval, since the background has a single
# radiation maximum. Check the time table and the exact comoving decay integral.
assert np.all(np.diff(T[u>.009])<0.)
assert abs(frac-(1-quad(lambda x:exp(-x),.01,50)[0]))<1.e-12
for rate in (0,.1,rel-1,1,10,100):
    mean=quad(lambda x:exp(-x)*exp(-rate*x),0,np.inf)[0]
    assert abs(mean-1/(1+rate))<1e-10
# de Sitter Bunch-Davies mode w = sqrt(pi/2) exp(-pi*rho/2) H^(1)_{i*rho}(q)
# up to a constant phase. Integrate independently in q.
mp.mp.dps=32
rho=mp.sqrt(128-mp.mpf('2.25'))
def integrand(q):
    val=mp.hankel1(1j*rho,q)*mp.exp(-mp.pi*rho/2)
    return float(mp.pi/2 * q*q * abs(val)**2)
exact=bg.HI/(2*pi)*sqrt(quad(integrand,0,1,epsabs=1e-12)[0])
approx=variance(400.,points=4001)[0]
print('Hankel vs integrated late-field RMS (GeV)',exact,approx)
assert abs(approx/exact-1)<5.e-6
print('PASS. These checks validate the equations used, not thermal equilibrium or a quantum-to-classical transition.')
# Step 36 coupling slope, assuming the background ansatz is a local vertex.
k=.40/sqrt(2)
print('Inverse slope f/k (GeV), k M1/f, k M2/f', f/k,k*bg.mx/f,10*k*bg.mx/f)
print('Counts with all sites favoring baryons, all opposite, or mixed',
      sum(signs==1),sum(signs==-1),sum(abs(signs)<1))
assert abs(rel*bg.YB-bg.c*yN*bias)<1e-23
