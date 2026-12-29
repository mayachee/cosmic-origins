"""Short CP-odd pulse. Track a small angular displacement and velocity after switch-off."""
from onset import *
from scipy.integrate import solve_ivp
from scipy.special import ndtri
def test(t,seed,trials):
    k,w,sd=spectrum(t)
    x,v=mean(t)
    shifts=np.array([x*beta,v,x*beta+v,force*F/(alpha*H**2),x*beta+v+force*F/(alpha*H**2)])/(sd*(alpha+beta))
    xyz=sites(8)
    d=np.rint(cdist(xyz,xyz,'sqeuclidean')).astype(np.int32)
    corr=np.sinc(np.outer(radius*exp(t)*np.sqrt(np.arange(257))/8,k)/pi)@w
    C=corr[d]
    C.flat[::len(C)+1]+=1e-12
    Lmat=np.linalg.cholesky(C)
    rng=np.random.default_rng(seed)
    lo=[];hi=[]
    for i in range(0,trials,256):
        vals=Lmat@rng.standard_normal((len(xyz),256))
        lo.extend(vals.min(axis=0));hi.extend(vals.max(axis=0))
    def counts(b):
        a=(np.asarray(lo)+b>0).sum()
        c=(np.asarray(hi)+b<0).sum()
        return np.array([a,c,trials-a-c])
    baseline=np.loadtxt(out/'grids.csv',delimiter=',',skiprows=1)
    prev=baseline[baseline[:,1]==seed][0]
    assert np.array_equal(counts(shifts[-1]),prev[3:6]) and np.array_equal(counts(shifts[-2]),prev[6:9])
    net=shifts[2]
    report=[t,seed,trials,*shifts,*counts(net),*counts(-net),bound(k,w,net,radius*exp(t)),*counts(shifts[0]),*counts(shifts[1]),*counts(net-shifts[3])]
    return report
def nonlinear(t):
    sd=spectrum(t)[2]
    x,v=mean(t)
    b=(beta*x+v)/((alpha+beta)*sd)
    dev=np.linspace(-6,6,81)
    dev=np.r_[dev,-b-.002,-b+.002]
    def rhs(n,y):
        a,v=y.reshape(2,-1)
        return np.r_[v,-3*v+2*kappa*np.sin(a)*(np.cos(a)-z)/(H**2*(1+eta))]
    y0=np.r_[x+sd*dev,v+alpha*sd*dev]/F
    start=solve_ivp(rhs,(0.,8.),y0,method='DOP853',rtol=1e-11,atol=1e-28,max_step=.04)
    final=solve_ivp(rhs,(8.,32.),start.y[:,-1],method='DOP853',rtol=1e-11,atol=1.e-15,max_step=.04)
    ang=final.y[:len(dev),-1]
    assert start.success and final.success and np.all(np.sign(ang)==np.sign(dev+b))
    assert max(abs(abs(ang)-th))<1e-8
    return len(dev)
def cutoff(t):
    k,w,sd=spectrum(t)
    x,v=mean(t)
    return bound(k,w,(beta*x+v)/((alpha+beta)*sd),radius*exp(t))
if __name__=='__main__':
    data=[]
    for i,t in enumerate([.1,.25,.5,1.,2.],1):
        row=test(t,44001+i,4096)
        print('Pulse row',*row,'local checks',nonlinear(t),flush=True)
        data.append(row)
    np.savetxt(out/'pulse.csv',data,delimiter=',',comments='',header='L,seed,trials,shift_position,shift_velocity,shift_both,shift_late,shift_persistent,pulse_pos,pulse_neg,pulse_mixed,reversed_pos,reversed_neg,reversed_mixed,pulse_failure_upper,position_pos,position_neg,position_mixed,velocity_pos,velocity_neg,velocity_mixed,flip_pos,flip_neg,flip_mixed')
    for lim in [.05,.01,.001]:
        print('Sufficient pulse duration for upper failure bound',lim,brentq(lambda t:cutoff(t)-lim,.05,1))
    def gap(L):
        x,v=mean(L)
        return beta*x+v-force*F/(alpha*H**2)
    print('Time at which an equal opposite force cancels the homogeneous growing mode',brentq(gap,.1,.5))
