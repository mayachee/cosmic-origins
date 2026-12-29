"""Keep the same comoving modes and Gaussian draws as handoff time changes."""
import grid
from grid import *
import csv
original=grid.sample
def paired(seed,mu,r,b,l,fraction,state,n,h,nwaves):
    t,k,u,p,D=wave(mu,r,b,l,fraction,state)
    rng=np.random.default_rng(seed)
    z=np.log(k)
    width=log(100)/nwaves
    centers=(np.arange(nwaves)+.5)*width
    directions=rng.normal(size=(nwaves,3))
    directions*=np.exp(centers[:,None])/np.linalg.norm(directions,axis=1)[:,None]
    noise=(rng.normal(size=nwaves)+1j*rng.normal(size=nwaves))*sqrt(width*l)/(2*pi*mu)
    # Use zero weight for modes outside the unstable band.
    noise[centers>log(exp(t)*sqrt(D))]=0
    x=h*(np.arange(n)-n//2)
    a,c,d=np.exp(1j*directions.T[:,:,None]*x)
    M=(a[:,:,None]*c[:,None,:]).reshape(nwaves,-1)
    def field(q):
        coeff=noise*np.interp(centers,z,q)
        return np.ascontiguousarray((M.T@(d*coeff[:,None])).real.reshape((n,)*3))
    return t,x,field(u),field(p)
grid.sample=paired
with open(root/'paired.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['seed','early_negative_share','standard_negative_share','late_negative_share'])
    for seed in range(80000,80064):
        w.writerow([seed]+[grid.trial(seed,fraction=frac)[11] for frac in [.03,.1,.3]])
d=np.loadtxt(root/'paired.csv',delimiter=',',skiprows=1)[:,1:]
category=np.where(d==1,-1,np.where(d==0,1,0))
print('Early, standard, late: uniform counts out of 64',np.sum(category!=0,axis=0))
print('Changes from standard',np.sum(category!=category[:,1:2],axis=0))
