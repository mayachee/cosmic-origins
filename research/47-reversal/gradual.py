from onset import *
from scipy.integrate import solve_ivp
def smooth(L,width,final):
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
        a[0]+=(1+(final-1)*ramp)*force*F/H**2
        return np.r_[p0,a]
    ini=solve_ivp(system,(-L,0),init,rtol=3e-9,atol=1e-11,method='DOP853')
    turn=solve_ivp(system,(0,width),ini.y[:,-1],rtol=3e-9,atol=1e-11,method='DOP853')
    assert turn.success and ini.success
    pos,vel=turn.y[:,-1].reshape(2,-1)
    mbar=((beta*pos[0]+vel[0])+final*force*F/(alpha*H**2)).real/(alpha+beta)
    kk=k*exp(-width)
    G=2**(nu-1)*gamma(nu)/kk**nu*(jv(nu,kk)*(vel[1:]+1.5*pos[1:])+kk*jvp(nu,kk)*pos[1:])
    sd=H/(2*pi)*sqrt(np.trapezoid(abs(G)**2,x=np.log(k0)))
    weights=abs(G)**2
    weights[[0,-1]]*=.5
    return mbar/sd,bound(k0,weights/weights.sum(),mbar/sd,radius)
def physical_roll(L,width,final):
    sd=spectrum(L)[2]
    # Sample a homogeneous growing perturbation at the start of the ramp.
    d=np.linspace(-6,6,301)
    x,v=mean(L)
    initial=np.r_[x+d*sd,v+alpha*d*sd]/F
    def eq(n,y):
        u,w=y.reshape(2,-1)
        r=.5*(1-cos(pi*min(1,n/width)))
        return np.r_[w,-3*w+(-(1-r)*u+r*2*kappa/H**2*np.sin(u)*(np.cos(u)-z)+(1+(final-1)*r)*force/H**2*np.cos(u))/(1+eta)]
    e=solve_ivp(eq,(0.,8.),initial,method='DOP853',rtol=2e-11,atol=1.e-29,max_step=min(width/12,.04))
    sol=solve_ivp(eq,(8.,32.),e.y[:,-1],method='DOP853',rtol=1e-11,atol=2.e-15,max_step=.04)
    assert e.success and sol.success
    u=sol.y[:len(d),-1]
    assert np.max(abs(abs(u)-th))<1.e-7
    assert np.min(np.diff(np.sign(u)))>=0
    return u[len(d)//2]*180/pi
if __name__=='__main__':
    for final in [0,-1]:
        for w in [.001,.05,.25,.5]:
            ans=smooth(.5,w,final)
            if w==.001:
                b=calc(.5)
                assert abs(ans[0]-(b[5]+(final-1)*b[8]))<.01
            print('Late force, ramp width, b, analytic failure bound',final,w,*ans,flush=True)
        for w in [.05,.25,.5]:
            print('Late force, width, homogeneous center final degrees',final,w,physical_roll(.5,w,final),flush=True)
