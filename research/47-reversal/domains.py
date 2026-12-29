"""Step 44. Project a finite-time Gaussian state onto its growing solution."""
import numpy as np
from scipy.special import jv,jvp,gamma
from scipy.integrate import trapezoid
from scipy.spatial.distance import cdist
from math import pi,exp,cos,sin,sqrt,log
from pathlib import Path
import reheating as bg
import csv
out=Path(__file__).parent
F=4.783215913943054e16
X=589870.6259145341
th=np.radians(24.638107855070277)
z=cos(th)
H=bg.HI
m=sqrt(2)*3.9612634383510366
kappa=m**2*cos(pi/4)/z
top2=2*kappa*(1-z)
nu=sqrt(2.25+top2/H**2)
alpha=nu-1.5
Ne=46.55831900718434
exitN=2.2921563941472556
R=exp(-exitN)
def grow(k,pre=1.):
    w=np.hypot(k,pre)
    u=k*np.sqrt(k/w)
    return 2**(nu-1)*gamma(nu)*u/k**nu*((.5-1j*w)*jv(nu,k)+k*jvp(nu,k))
def power(low=1.,high=256.,pre=1.,n=8193):
    K=np.geomspace(low,high,n)
    P=(H/(2*pi))**2*abs(grow(K,pre))**2
    weights=P.copy()
    weights[[0,-1]]*=.5
    weights*=log(high/low)/(n-1)
    return K,weights/weights.sum(),sqrt(weights.sum())
def sites(res):
    p=np.arange(-res,res+1)
    a=np.stack(np.meshgrid(p,p,p,indexing='ij'),axis=-1).reshape(-1,3)
    return a[(a*a).sum(1)<=res**2]
def run(label,low=1.,pre=1.,delay=0.,high=256.,res=8,trials=4096,seed=44001):
    k,w,sigma=power(low,high,pre)
    xyz=sites(res)
    radius=R*exp(delay)
    d=np.rint(cdist(xyz,xyz,'sqeuclidean')).astype(np.int32)
    radii=radius*np.sqrt(np.arange(4*res*res+1))/res
    corr=np.sinc(np.outer(radii,k)/pi)@w
    cov=corr[d]
    cov.flat[::len(xyz)+1]+=1e-12
    L=np.linalg.cholesky(cov)
    rng=np.random.default_rng(seed)
    f=[]
    j=np.where(xyz[:,0]==-res)[0][0]
    l=np.where(xyz[:,0]==res)[0][0]
    keep=[]
    for start in range(0,trials,256):
        vals=L@rng.standard_normal((len(xyz),min(256,trials-start)))
        a=vals>0
        p=a.mean(axis=0)
        coarse=a[np.all(xyz%2==0,axis=1)].mean(axis=0)
        f.append(np.stack([p,coarse,(a[j]==a[l]).astype(float),abs(vals).min(axis=0),abs(vals).max(axis=0)],axis=1))
        if label=='base' and start==0:
            for mask in [p==1,(p>.35)&(p<.65),p==0]:
                keep.append(vals[:,np.flatnonzero(mask)[0]])
            np.savez(out/'examples.npz',xyz=xyz,field=np.array(keep))
    data=np.vstack(f)
    p,c,e,lo,hi=data.T
    pop=(p==1).sum()
    neg=(p==0).sum()
    pair=1-np.arccos(corr[-1])/pi
    assert abs(e.mean()-pair)<6*np.sqrt(pair*(1-pair)/trials)
    np.savetxt(out/(label+'.csv'),data,delimiter=',',header='positive_fraction,coarse_positive,ends_agree,min_abs_sigma,max_abs_sigma',comments='')
    return [label,low,high,pre,delay,seed,trials,len(xyz),sigma,delay+log(th*F/sigma)/alpha,pop,neg,trials-pop-neg,(pop+neg)/trials,((c==0)|(c==1)).mean(),pair,e.mean(),lo.min(),hi.max()]
if __name__=='__main__':
    print('H, hill mass, nu, growth, R',H,sqrt(top2),nu,alpha,R)
    with (out/'survey.csv').open('w',newline='') as file:
        wr=csv.writer(file)
        wr.writerow('label,low,high,pre,delay,seed,trials,sites,sigma_GeV,N_linear_marker,matter,antimatter,mixed,uniform,coarse_uniform,pair_theory,pair_sample,min_abs,max_abs'.split(','))
        for i,(name,kw) in enumerate([('base',dict(trials=8192)),('longer',dict(low=.25)),('shorter',dict(low=4)),('heavy',dict(pre=4)),('delay1',dict(delay=1)),('delay2',dict(delay=2)),('late',dict(delay=exitN)),('highK',dict(high=512))]):
            row=run(name,seed=44001+i,**kw)
            wr.writerow(row)
            print(*row,flush=True)
