"""Run matched 10D trajectories with independently specified, conserved flux."""
import numpy as np, csv
from pathlib import Path
from itertools import permutations,combinations
from math import sqrt
from scipy.optimize import brentq
root=Path(__file__).resolve().parent
LAM=.775
def save(name,rows):
    with (root/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def equilibrium(flux,m,lam=LAM):
    a=(np.asarray(flux,dtype=float)/m)**2
    d=9-2*len(a)
    if d==9:return np.zeros(0),sqrt(lam/36),np.zeros(0)
    if d==1 or min(a)<=0:return
    def s(L):return np.sqrt(1-8*a*L)
    def x(L):return (1+s(L))/(4*a)
    def F(L):return 4*L+np.sum(a*x(L)**2)
    def slope(L):return 4-.5*np.sum(1+1/s(L))
    peak=brentq(slope,0,(1-1e-11)/(8*max(a)),xtol=1e-18)
    if not F(0)<lam<F(peak):return
    L=brentq(lambda L:F(L)-lam,0,peak,xtol=1e-18)
    u=x(L);w=a*u*u
    M=np.diag(2*u*s(L))-np.outer(np.sqrt(w),np.sqrt(w))
    eig=np.linalg.eigvalsh(M)
    assert eig.min()>0
    return u,sqrt(L/d),eig
def initial(a,z):
    v=z-z.mean(0)
    h=np.sqrt((LAM+np.sum(a/16-1/4)+(v*v).sum(0))/36)
    return np.vstack([np.full(v.shape,.25),h,h+v])
def rhs(y,a):
    x=y[:4];h=y[4];q=y[5:]
    L=(LAM-(a*x*x).sum(0))/4;theta=h+2*q.sum(0)
    return np.concatenate([-2*x*q,(L-h*theta)[None],L+2*a*x*x-x-q*theta])
def step(y,a,dt):
    k=rhs(y,a);l=rhs(y+dt*k/2,a);m=rhs(y+dt*l/2,a);n=rhs(y+dt*m,a)
    return y+dt/6*(k+2*l+2*m+n)
def residual(y,a):
    x,h,b=y[:4],y[4],y[5:]
    return abs(((h+2*b.sum(0))**2-h*h-2*(b*b).sum(0))/2+(x-a*x*x).sum(0)-LAM)
def classify(y,flux,m,tol=1e-4):
    count=np.full(y.shape[1],-1)
    for n in range(4):
        for ix in combinations(range(4),n):
            res=equilibrium([flux[i] for i in ix],m)
            if res is None:continue
            u,h,_=res;target=np.r_[np.zeros(4),np.full(5,h)]
            for i,b in zip(ix,u):target[i]=b;target[i+5]=0
            mask=np.max(abs(y-target[:,None]),axis=0)<tol
            assert np.all(count[mask]==-1)
            count[mask]=9-2*n
    count[y[4]+2*y[5:].sum(0)<-2]=-2
    return count
def integrate(flux,m,z,scale=1):
    a=((np.asarray(flux)/m)**2)[:,None];y=initial(a,z)
    err=residual(y,a);snaps={}
    frozen=np.zeros(y.shape[1],bool)
    for t0,t1,h in [(0,2,.0025),(2,10,.025),(10,100,.05),(100,200,.05)]:
        for j in range(round((t1-t0)/h)*scale):
            proposal=step(y,a,h/scale)
            if frozen.any():proposal[:,frozen]=y[:,frozen]
            y=proposal
            frozen |= (y[4]+2*y[5:].sum(0)<-2)
            err=np.maximum(err,residual(y,a))
        assert np.isfinite(y).all() and (y[:4]>0).all()
        snaps[t1]=y.copy()
    return y,err,snaps
MIX=(2,4,6,8)
VEL=np.array(list(permutations([-1.,-.5,0.,1.5]))).T
if __name__=='__main__':
    z=np.loadtxt(root/'starting-draws.csv',skiprows=1,delimiter=',').T
    rows=[]
    for label,flux,m,v in [('permutations',MIX,3,VEL),('reference',(3,3,3,3),3,z),('mixed',MIX,3,z),('neighbor',(9,10,11,10),10,z)]:
        y,err,snaps=integrate(flux,m,v)
        counts=classify(y,flux,m)
        tight=classify(y,flux,m,1e-6)
        early=classify(snaps[100],flux,m)
        row=dict(label=label,m=m,flux=' '.join(map(str,flux)),runs=v.shape[1],**{'d'+str(j):int(sum(counts==j)) for j in (3,5,7,9)},contracting=int(sum(counts==-2)),unmatched=int(sum(counts==-1)),changed_tight=int(sum(counts!=tight)),changed_at_100=int(sum(counts!=early)),max_constraint_error=err.max())
        print(row,flush=True)
        rows.append(row)
        np.savetxt(root/(label+'.csv'),np.vstack([counts,early,tight,v,y,err]).T,delimiter=',',header='d,d_at_100,d_tight,v1_raw,v2_raw,v3_raw,v4_raw,x1,x2,x3,x4,H,h1,h2,h3,h4,max_constraint_error',comments='')
    save('counts.csv',rows)
