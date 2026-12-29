"""Recompute example paths with adaptive steps, integrated B and separate event roots."""
from experiment import compile_kernel,run,np
from scipy.integrate import solve_ivp
from scipy.special import erf
from math import pi
def path(th,b,a=.6,sigma=.3,end=14.):
    u=0.
    y=np.r_[np.zeros(18),36.,np.zeros(9)]
    clear=np.zeros(9,dtype=bool)
    error=0.
    while u<end:
        def rhs(t,y):
            x,p,B=y[:9],y[9:18],y[18]
            P=4*np.exp(-x)*clear
            w=np.maximum(np.expm1(2*x)/sigma**2,0)
            s=np.sqrt(w[w>0])
            weight=np.exp(-b@w)/np.prod(np.sqrt(pi)*erf(s)/(2*s))
            return np.r_[p,.5*(P/B-(1-p@p)*p),-B*(p@p),2*a*np.exp(-t/2)/np.sqrt(B)*weight*~clear]
        pending=np.where(~clear)[0]
        def event(t,y):
            return (y[19:]-th)[pending].max()
        event.terminal=True
        sol=solve_ivp(rhs,(u,end),y,method='DOP853',rtol=1e-9,atol=1e-11,max_step=.75,events=event if len(pending) else None)
        assert sol.success
        E=4*(9-clear.sum())+4*np.exp(-sol.y[:9][clear]).sum(axis=0)
        error=max(error,np.max(np.abs(sol.y[18]*(1-(sol.y[9:18]**2).sum(axis=0))-E)))
        u=sol.t[-1]; y=sol.y[:,-1]
        if sol.status==0:break
        clear[pending[np.argmax((y[19:]-th)[pending])]]=True
    return clear.sum(),np.exp(y[:9]).max(),error
if __name__=='__main__':
    n=120
    b=np.random.default_rng(9137).random((n,20,9,9))[:,:1].copy()**2
    t=np.random.default_rng(310729).exponential(size=(n,9))
    answers=np.array([path(tt,bb[0]) for tt,bb in zip(t,b)])
    kernel=compile_kernel()
    for step in [.05,.0125,.003125]:
        sim=run(kernel,t,b,.6,.3,1,step)
        mismatches=np.sum(sim[:,0]!=answers[:,0])
        worst=max(abs(sim[:,7]-answers[:,1]))
        print(step,'mismatched counts',mismatches,'of',n,'max abs difference in largest radius',worst)
    print('Maximum adaptive constraint error',answers[:,2].max())
    assert mismatches<=1 and answers[:,2].max()<1e-6
