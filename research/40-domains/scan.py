from grid import *
from scipy.stats import binomtest
import csv
with open(root/'onset.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['mu','r','beta','lambda','split','onset','delay_vs_separation','rho','two_point_same','rms_over_H','mass_at_min_over_H','last_unstable_K'])
    for r in np.linspace(1.,1.45,19):
        w.writerow(simulate(r=r))
    for mu in [3,4,5,6,7,8,10,12,16,24]:
        if mu!=8:w.writerow(simulate(mu))
p=simulate()
q=simulate(n=2401,method='RK45',tol=2e-9,kmax=300.)
print('Base parameters and results',p)
print('Absolute differences with finer RK45 computation',abs(p-q))
assert np.max(abs(p-q)[4:9])<1.e-4
print('Critical r for this linear marker',brentq(lambda r:simulate(r=r)[6],1.10,1.2))
print('95 percent exact binomial interval conditional on the simulation assumptions',binomtest(int(np.sum(np.isin(np.loadtxt(root/'trials.csv',delimiter=',',skiprows=1)[:,11],[0,1]))),160).proportion_ci())
# Independent small-grid check against a high-order ODE solver.
from scipy.integrate import solve_ivp
from scipy.ndimage import laplace
def ode(t,z):
    a,b=z.reshape(2,3,3,3)
    return np.r_[b.ravel(),(-3*b+exp(-2*t)/.025**2*laplace(a,mode='nearest')+64*(1-1.1**2*exp(-.5*t)-a*a)*a).ravel()]
z0=np.random.default_rng(42).normal(scale=.15,size=54)
ref=solve_ivp(ode,[1.8,2.4],z0,rtol=1e-11,atol=1e-13,method='DOP853').y[:,-1]
errors=[]
for steps in [40,80,160,320]:
    y,v=z0.copy().reshape(2,3,3,3)
    evolve(3,.025,1.8,2.4,steps,8.,1.1,.25,y,v)
    errors.append(np.max(abs(ref-np.r_[y.ravel(),v.ravel()])))
print('3D stencil check. Maximum errors as dt is halved',errors)
assert np.allclose(np.array(errors[:-1])/errors[1:],4.,rtol=.06)
