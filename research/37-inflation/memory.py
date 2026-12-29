"""Step 37. Natural units. Temperatures and decay widths in GeV."""
from pathlib import Path
from math import log, sqrt, exp, pi
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
import numpy as np
import sys
base=Path(__file__).resolve().parent
sys.path[:0]=[str(base.parent/d) for d in ['33-reheating','36-vacuum']]
import reheating as bg
import vacuum as vac
row=bg.evolve(1e6)
gamma,Tmax,se,N=row[1],row[2],row[4],row[7]
stretch=(se/bg.s0)**(1/3)
Om,Or,Ok=.315,9.2e-5,-.001
Ol=1-Om-Or-Ok
radius=quad(lambda a:1/sqrt(Or+Om*a+Ok*a**2+Ol*a**4),0,1,epsabs=1e-12)[0]
need=log(radius*bg.HI/(bg.H0*stretch))
cover=exp(N-need)
tc=vac.threshold(vac.rule(48))
def rhs(u,y):
    b,z,L=y
    return bg.HI/gamma*sqrt(exp(-u)/b+z/b**2-(bg.ai*exp(N)*bg.HI)**-2),b*exp(-u),1/b
sol=solve_ivp(rhs,(0,50),[1,0,0],method='DOP853',rtol=2e-11,atol=1e-16,dense_output=True)
assert sol.success
def T(u):
    b,z,L=sol.sol(u)
    return (bg.rhoi*z/bg.C)**.25/b
up=brentq(lambda u:T(u)-tc,0,1e-6,xtol=1e-23)
down=brentq(lambda u:T(u)-tc,1e-5,10)
u99=log(100)
def reach(u):
    return bg.H0*stretch/gamma*(sol.sol(u)[2]-sol.sol(down)[2])/radius
J=quad(lambda z: ((T(exp(z))/tc)**2-1)*exp(z),log(up),log(down),epsabs=1e-11)[0]
def hot(k):
    # Logarithmic amplitude. Start with |s|=1 when the plasma first reaches Tc.
    def rhs(x,w):
        u=exp(x)
        return [-k*u*(exp(2*w[0])+(T(u)/tc)**2-1)]
    ans=solve_ivp(rhs,[log(up),log(down)],[0.],rtol=1e-10,atol=1e-12,method='DOP853')
    assert ans.success
    return exp(ans.y[0,-1])
if __name__=='__main__':
    print('Horizon in c/H0 units and billion light years',radius,radius/bg.H0*6.582119569e-25/(365.25*86400*1e9))
    print('Initial radius cm',1/bg.HI*1.97327e-14)
    print('Stretch after inflation, N available, N required and radius ratio',stretch,N,need,cover)
    print('Minimum initial radius in units of 1/HI',1/cover)
    print('Tc, peak, peak/Tc',tc,Tmax,Tmax/tc)
    print('Hot start/end in lifetimes',up,down,'duration in seconds',(down-up)/gamma*6.582119569e-25)
    print('Parent fraction remaining at cooling',exp(-down))
    print('Light reach fraction at 99%, inverse fraction, present equivalent AU',reach(u99),1/reach(u99),reach(u99)*radius/bg.H0*1.97327e-16/1.495978707e11)
    print('Hot integral J',J)
    print('Rate ratio, remaining magnitude and upper bound')
    for k in [.1,1,10,50,100,1000]:
        m=hot(k)
        print(k,m,exp(-k*J))
        assert 0<m<=exp(-k*J)*(1+1e-7)
    A=vac.rule(48)(2e7)
    print('Alternate Tc=2e7. Minimum equilibrium magnitude, integrated magnitude, coverage at g=0.40, g fitted')
    print(sqrt(1-(Tmax/2e7)**2), A, A*vac.peak/vac.target,sqrt(vac.target/(vac.C*A)))
    np.savetxt(base/'memory.csv',[[k,hot(k),exp(-k*J)] for k in np.geomspace(.1,1000,65)],delimiter=',',header='relaxation_over_width,remaining_amplitude,upper_bound',comments='')
