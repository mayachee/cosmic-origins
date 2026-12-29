"""Independent time evolution of representative modes and local nonlinear seeds."""
from onset import *
from scipy.integrate import solve_ivp
def linear(k,L):
    x=k*exp(L)
    w=np.hypot(x,1.)
    u0=x*sqrt(x/w)
    init=[u0+0j,(-1-1j*w)*u0]
    def eq(n,y):
        return y[1],-3*y[1]-(k*k*exp(-2*n)+1)*y[0]
    sol=solve_ivp(eq,(-L,0),init,rtol=1e-11,atol=1e-13,method='DOP853')
    assert sol.success
    def after(n,y):
        return y[1],-3*y[1]-(k*k*exp(-2*n)-top2/H**2)*y[0]
    sol=solve_ivp(after,(0,14),sol.y[:,-1],rtol=1e-11,atol=1e-13,method='DOP853')
    assert sol.success
    return sol.y[0,-1]*exp(-alpha*14)
def local(L,sgn=1):
    # Correlated mean displacement and velocity before release.
    def stable(t,y):
        return y[1],-3*y[1]-y[0]+sgn*force*F/H**2
    p0=solve_ivp(stable,(-L,0),[0.,0.],rtol=1e-12,atol=1e-15,method='DOP853')
    x,v=p0.y[:,-1]
    assert max(abs(p0.y[:,-1]-sgn*np.array(mean(L))))<1e-11
    row=calc(L)
    sd,b=row[4],sgn*row[5]
    # Pure growing perturbations, close to and far from the decision boundary.
    seeds=np.r_[np.arange(-5.,6.),-b-.002,-b+.002]
    init=np.r_[x+seeds*sd,v+alpha*seeds*sd]/F
    def hill(t,y):
        angle,vel=y.reshape(2,-1)
        return np.r_[vel,-3*vel+(2*kappa*np.sin(angle)*(np.cos(angle)-z)+sgn*force*np.cos(angle))/(H**2*(1+eta))]
    early=solve_ivp(hill,(0,8),init,rtol=1e-11,atol=1e-28,method='DOP853',max_step=.04)
    late=solve_ivp(hill,(8,32),early.y[:,-1],rtol=1e-11,atol=1.e-15,method='DOP853',max_step=.04)
    a=late.y[:len(seeds),-1]
    assert late.success and early.success and max(abs(abs(a)-th))<1e-8
    assert np.all(np.sign(a)==np.sign(seeds+b))
    return len(seeds)
def smooth(L,width):
    # Stable for L, then m^2/H^2 crosses in a smooth ramp over width.
    # Compare initial K in [1, 256], common to all runs.
    k0=np.geomspace(1,256,2049)
    k=k0*exp(-L)
    w=np.hypot(k0,1.)
    u=k0*np.sqrt(k0/w)
    x,v=0.,0.
    init=np.r_[np.r_[x,u+0j],np.r_[v,(-1-1j*w)*u]]
    def system(n,y):
        f,p0=y.reshape(2,-1)
        ramp=0 if n<=0 else .5*(1-cos(pi*min(n/width,1)))
        d=1-(1+top2/H**2)*ramp
        a=-3*p0-(d+np.r_[0.,k*k*exp(-2*n)])*f
        a[0]+=force*F/H**2
        return np.r_[p0,a]
    ini=solve_ivp(system,(-L,0),init,rtol=3e-9,atol=1e-11,method='DOP853')
    turn=solve_ivp(system,(0,width),ini.y[:,-1],rtol=3e-9,atol=1e-11,method='DOP853')
    assert turn.success and ini.success
    pos,vel=turn.y[:,-1].reshape(2,-1)
    mbar=((beta*pos[0]+vel[0])+force*F/(alpha*H**2)).real/(alpha+beta)
    kk=k*exp(-width)
    G=2**(nu-1)*gamma(nu)/kk**nu*(jv(nu,kk)*(vel[1:]+1.5*pos[1:])+kk*jvp(nu,kk)*pos[1:])
    sd=H/(2*pi)*sqrt(np.trapezoid(abs(G)**2,x=np.log(k0)))
    weights=abs(G)**2
    weights[[0,-1]]*=.5
    return mbar/sd,bound(k0,weights/weights.sum(),mbar/sd,radius)
if __name__=='__main__':
    count=0
    for L in [.1,.25,.5,1.]:
        e=max(abs(linear(k,L)/modes(k,L)-1) for k in [.95,2,4,12,64,150])
        assert e<1e-6
        count+=local(L,1)+local(L,-1)
        row=calc(L)
        dense=calc(L,n=16385,kmax=512)
        print('L, max mode error, b std and dense, failure bound std and dense',L,e,row[5],dense[5],row[7],dense[7])
        assert abs(row[7]/dense[7]-1)<1e-3
    print('Nonlinear local seed checks',count)
    for width in [.001,.05,.25,.5]:
        ans=smooth(.5,width)
        print('L=.5 with ramp, width, b and upper bound',width,*ans)
        if width==.001:assert abs(ans[0]-calc(.5)[5])<.01
    print('PASS')
