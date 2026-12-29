from analyze import *
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
# Independent check on isotropic trajectory using only the Friedmann constraint.
# Solve in log radius by quadrature in the initial proper-time convention.
def elapsed(x,k=.25):
    return quad(lambda y:2*exp(5*y)/(k*k+np.expm1(2*y)**2)**.25,0,x,epsabs=1e-9,epsrel=1e-11)[0]
def shear(delta,k=.25):
    # Without proposals, velocities have an initial traceless splitting.
    # h is the log-time derivative dx/ds. Set the constraint exactly at s=0.
    dev=delta*np.linspace(-1,1,9)
    h=dev+np.sqrt(1+dev@dev/72)
    def rhs(s,y):
        x=y[:9]; h=y[9:]; u=(k*k/9)*np.exp(-2*x)
        e=np.sqrt(u.sum()+4*np.sinh(x)**2)
        pressure=u*np.sum(1/e)-2*np.sinh(2*x)/e
        F=pressure+(e.sum()-pressure.sum())/8
        return np.r_[h,h*(1-h.sum())+4/k*np.exp(2*s-x.sum())*F]
    sol=solve_ivp(rhs,[0,48],np.r_[np.zeros(9),h],method='DOP853',rtol=1e-11,atol=1e-13,t_eval=np.arange(0,48.1,.25))
    assert sol.success
    x=sol.y[:9];h=sol.y[9:]
    e=np.sqrt((k*k/9*np.exp(-2*x)).sum(0)+4*np.sinh(x)**2)
    ratio=.5*(h.sum(0)**2-(h**2).sum(0))/(4/k*np.exp(2*sol.t-x.sum(0))*e.sum(0))
    assert abs(ratio-1).max()<1e-8
    return [dict(velocity_spread=delta,s=t,smallest=np.exp(xx.min()),largest=np.exp(xx.max()),log_radius_spread=np.ptp(xx),error=abs(rr-1)) for xx,t,rr in zip(x.T,sol.t,ratio)]
if __name__=='__main__':
    for seed in [100003,100004,100014]:
        run('cutoff',.4,n=1,seed=seed,trace=1,tag=f'seed{seed}_')
    trace=readrun('cutoff',.4,'seed100003_')
    assert np.all(trace['winding_mask']==511)
    end=exp(brentq(lambda x:elapsed(x)-4*np.expm1(24),0,10))
    print('s=24 radii on the no-jump trajectory, quadrature and RK4',end,trace['R1'][-1])
    assert abs(trace['R1'][-1]/end-1)<1e-5
    out=[]
    for amp in [.001,.01,.05]:
        rows=shear(amp)
        print('velocity parameter',amp,'radii at s=24, 48 and late log slope',rows[96]['smallest'],rows[96]['largest'],rows[-1]['smallest'],rows[-1]['largest'],np.log(rows[-1]['log_radius_spread']/rows[-33]['log_radius_spread'])/8)
        out+=rows
    save('shear.csv',out)
