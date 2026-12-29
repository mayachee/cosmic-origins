from experiment import compile_solver,run,np,P,subprocess
from scipy.integrate import solve_ivp
from math import exp,sqrt
def adaptive(draws):
    # Integrate B independently instead of reconstructing it from E/D.
    y=np.r_[np.zeros(18),40.,0.]
    bath=4.; opened=np.zeros(9,dtype=bool); u=0.;error=0.; returns=0
    for threshold,mark in draws:
        def rates(t,y):
            R=np.exp(y[:9]); d=np.where(opened,2.,-2.)*(R-1/R)
            return 1.6*exp(-t/2)*R**2/np.sqrt(y[18])*np.exp(-np.maximum(0.,d)/.12)*(d<=bath)
        def rhs(t,y):
            R=np.exp(y[:9]); p=y[9:18]
            P=np.where(opened,4/R,2/R-2*R)
            return np.r_[p,.5*(P/y[18]-(1-p@p)*p),-y[18]*(p@p),rates(t,y).sum()]
        def event(t,y):return y[19]-threshold
        event.terminal=True
        sol=solve_ivp(rhs,(u,40),y,events=event,method='DOP853',rtol=3e-10,atol=1e-12,max_step=1.)
        assert sol.success
        R=np.exp(sol.y[:9])
        E=bath+np.where(opened[:,None],4/R,2/R+2*R).sum(axis=0)
        error=max(error,np.max(abs(sol.y[18]*(1-(sol.y[9:18]**2).sum(axis=0))-E)))
        u=sol.t[-1];y=sol.y[:,-1]
        if sol.status==0:
            assert threshold-y[19]>2*.8*(9+.5*40**1.5)*exp(-u/2)
            return opened.sum(),returns,error
        y[19]=0
        rates0=rates(u,y)
        i=np.searchsorted(rates0.cumsum(),mark*rates0.sum())
        r=exp(y[i])
        bath-=(2 if opened[i] else -2)*(r-1/r)
        assert bath>=0
        returns+=int(opened[i])
        opened[i]=not opened[i]
    raise RuntimeError('not enough draws')
if __name__=='__main__':
    subprocess.run(['g++','-O2',str(P/'draws.cpp'),'-o',str(P/'draws')],check=True)
    vals=np.fromstring(subprocess.check_output([str(P/'draws')]).decode(),sep=' ').reshape(72,60,2)
    lib=compile_solver()
    v=np.array([adaptive(d) for d in vals])
    print('Adaptive solver maximum constraint deviation',v[:,2].max())
    for step in [.05,.025,.0125]:
        _,z=run(lib,a=.8,n=len(vals),step=step)
        print('Mismatches in 72 final counts and creation counts',np.sum(z[:,0]!=v[:,0]),np.sum(z[:,2]!=v[:,1]))
    assert np.all(v[:,:2]==z[:,[0,2]]) and v[:,2].max()<1e-6
    for r in [.5,.99,1.,1.1,1.4,2]:
        cost=2*(r-1/r)
        ratio=exp(-max(0,cost)/.12)/exp(-max(0,-cost)/.12)
        assert abs(ratio/exp(-cost/.12)-1)<1e-12
    print('Fixed-radius detailed balance checks passed.')
