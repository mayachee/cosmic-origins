"""Independent scale-factor solution. No temperature table in the integration."""
from math import sqrt, exp, pi
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / '33-reheating'))
import reheating as bg
from vacuum import rule, threshold, peak, target

def integrated(tc):
    gamma = sqrt(bg.C/3)*1e12/bg.M
    # n=ln(a/a_end), X and R are the comoving reservoir and radiation.
    def rhs(n,state):
        X,R,A = state
        H = bg.HI*sqrt(X*exp(-3*n)+R*exp(-4*n))
        T = (bg.rhoi*max(0.,R)/bg.C)**.25*exp(-n)
        loss = gamma*X/H
        return -loss, exp(n)*loss, loss*sqrt(max(0.,1-(T/tc)**2))
    sol = solve_ivp(rhs,(0,11),[1.,0.,0.],rtol=1e-10,atol=1e-14,method='DOP853',max_step=0.02)
    assert sol.success and abs(sol.y[0,-1]) < 1e-12
    return sol.y[2,-1]
ref=rule(48)
for tc in [5e5,1e6,2e6,1e7]:
    different = integrated(tc)
    print('Tc, weighted sum, direct integration, absolute difference',tc,ref(tc),different,abs(different-ref(tc)))
    assert abs(different-ref(tc)) < 2e-5
root=brentq(lambda t: integrated(t)*peak-target,1.2e6,1.5e6,xtol=.01)
print('Critical temperature from scale-factor ODE',root)
assert abs(root/threshold(ref)-1)<1e-5
print('PASS. Consistency of two solvers with the same physical assumptions.')
