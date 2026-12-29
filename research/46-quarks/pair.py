"""A degenerate pair cancels the unwanted angular force at tree level."""
from match import *
from domains import top2,kappa,z,th
from scipy.integrate import solve_ivp
p=.01
q=.01
eta=(p*M/F)**2
slope=p*q*flat
crit=top2*F**2/(p*p*M**4)
print('p, |q|, kinetic correction, equivalent positive xi, shift in sigma, single-site probability',p,q,eta,slope,slope/unit,.5*(1+erf(slope/unit/sqrt(2))))
print('Inverse-mass-squared fractional splitting for extra curvature = original (linear estimate)',crit)
print('Matching q for reference 95% grid threshold at fixed p',threshold/(p*flat))
print('Maximum relative shift in angle near the unperturbed well',abs(slope*R*np.cos(th)/(2*kappa*sin(th)**2*th)))
for case in fields:
    for s in [-1,0,1]:
        print(case,s,signs(case,s*slope))
# Compare the exact eliminated potential with the analytic angular slope.
import mpmath as mp
mp.mp.dps=80
def energy(theta,sign,delta=0):
    m=mp.mpf(M)
    r=mp.mpf(p)
    t=mp.mpf(sign)*q*mp.mpf(I)
    # sin mediator squared mass M^2, cos mediator squared mass M^2(1+delta).
    b1=m*(r*mp.sin(theta)+t)
    b2=m*r*mp.cos(theta)/(1+delta)
    return m**2*(b1**2+(1+delta)*b2**2)/2-m**3*((r*mp.sin(theta)+t)*b1+r*mp.cos(theta)*b2)
for s in [-1,1]:
    for ang in [-.7,.05,.9]:
        expected=-mp.mpf(s)*p*q*I*mp.mpf(M)**4*mp.cos(ang)
        assert abs(mp.diff(lambda x:energy(x,s),ang)/expected-1)<1e-14
delta=mp.mpf('1e-11')
exact=mp.diff(lambda x:energy(x,1,delta),mp.mpf('0'),2)
assert abs(exact/(-mp.mpf(M)**4*p*p*delta/(1+delta))-1)<1e-14
# Local roll from Step 45 growing trajectories, with angular force from the pair.
def trial(sign):
    init=np.array([-3.,-1.6,-1.5,-.5,0.,.5,1.5,1.6,3.])
    amps=sigma*init/F
    def rhs(n,y):
        x,v=y.reshape(2,-1)
        return np.r_[v,-3*v+(2*kappa*np.sin(x)*(np.cos(x)-z)+sign*slope*R*np.cos(x))/(H**2*(1+eta))]
    early=solve_ivp(rhs,(0,8),np.r_[amps,alpha*amps],method='DOP853',rtol=1e-11,atol=1e-27,max_step=.05)
    late=solve_ivp(rhs,(8,32),early.y[:,-1],method='DOP853',rtol=1e-11,atol=1e-15,max_step=.04)
    final=late.y[:len(init),-1]
    assert early.success and late.success and np.array_equal(np.sign(final),np.sign(init+sign*slope/unit))
    assert max(abs(abs(final)-th))<1e-8
    print('Local roll, sign and final angles (deg)',sign,np.degrees(final).round(3))
for s in [-1,1]:trial(s)
print('PASS. Trial interactions are assumptions, not inferred couplings.')
