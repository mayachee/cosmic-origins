from modes import *
import ctypes as ct
from functools import lru_cache
P=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
evolve=ct.CDLL(str(root/'lattice.so')).evolve
evolve.restype=None
I=ct.c_int
F=ct.c_double
evolve.argtypes=[I,F,F,F,I,F,F,F,P,P]
@lru_cache(None)
def wave(mu,r,b,l,fraction,state):
    return simulate(mu,r,b,l,n=1001,fraction=fraction,spectrum=True,state=state)
def sample(seed,mu=8.,r=1.1,b=.25,l=.01,fraction=.1,state='instant',n=31,h=.025,nwaves=512):
    t,k,u,p,D=wave(mu,r,b,l,fraction,state)
    rng=np.random.default_rng(seed)
    z=np.log(k)
    K=exp(t)*sqrt(D)
    width=log(K/k[0])/nwaves
    centers=z[0]+(np.arange(nwaves)+.5)*width
    dirs=rng.normal(size=(nwaves,3))
    dirs*=np.exp(centers[:,None])/np.linalg.norm(dirs,axis=1)[:,None]
    noise=(rng.normal(size=nwaves)+1j*rng.normal(size=nwaves))*sqrt(width*l)/(2*pi*mu)
    grid=h*(np.arange(n)-n//2)
    a,c,d=np.exp(1j*dirs.T[:,:,None]*grid)
    mat=(a[:,:,None]*c[:,None,:]).reshape(nwaves,-1)
    def field(q):
        coeff=noise*np.interp(centers,z,q)
        return np.ascontiguousarray((mat.T@(d*coeff[:,None])).real.reshape((n,)*3))
    return t,grid,field(u),field(p)
def energy(y,v,N,h,mu,r,b):
    d=1-r*r*exp(-2*b*N)
    E=v**2/2+mu**2*(y**4/4-d*y**2/2)
    tot=E.sum()+exp(-2*N)/(2*h**2)*sum(np.sum(np.diff(y,axis=i)**2) for i in range(3))
    B2=1+2*sqrt(max(0,tot/mu**2+y.size/4))
    guard=3*B2*exp(-4*N)/h**4
    return E,tot,guard
def trial(seed,mu=8.,r=1.1,b=.25,l=.01,fraction=.1,state='instant',n=31,h=.025,nwaves=512,dt=.015,end=6.,images=False):
    t,x,y,v=sample(seed,mu,r,b,l,fraction,state,n,h,nwaves)
    X,Y,Z=np.ogrid[:n,:n,:n]
    mask=(x[X]**2+x[Y]**2+x[Z]**2)<=exp(-2*sep)
    def summary(N):
        E,tot,guard=energy(y,v,N,h,mu,r,b)
        return (np.mean(y[mask]<0),np.mean((E[mask]+guard)<0),np.max(E[mask])+guard,tot/y.size)
    data=[seed,t,mask.sum(),*summary(t)]
    frames=[y[:,:,n//2].copy()] if images else []
    for target in (sep,end):
        assert target>t
        evolve(n,h,t,target,int(np.ceil((target-t)/dt)),mu,r,b,y,v)
        t=target
        data.extend(summary(t))
        if images:frames.append(y[:,:,n//2].copy())
    if images:return x,np.array(frames)
    return data
header='seed,start,sites,initial_negative,initial_certified,initial_margin,initial_energy,exit_negative,exit_certified,exit_margin,exit_energy,end_negative,end_certified,end_margin,end_energy'
if __name__=='__main__':
    import csv
    with (root/'trials.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(header.split(','))
        for seed in range(40000,40160):
            data=trial(seed)
            w.writerow(data)
            if seed%20==0:print(data,flush=True)
