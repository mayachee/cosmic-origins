"""State counting and memory readout for a separable, effective extension of Step 22."""
from tensor import base,np
from math import comb
from scipy.special import logsumexp,expit
from scipy.optimize import brentq
import csv
K=np.arange(10);C=np.array([comb(9,k) for k in K]);L=4096
A=4/3*(2*np.pi**4/15)**.25
def save(name,rows):
    with open(base/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def density(R,mode):
    if mode=='flat':return np.zeros_like(R)
    if mode=='power':return 3*np.log(R)
    if mode=='photon':return A*R**.75
    raise ValueError(mode)
def background(b,mode,cap,limit=L):
    # m is the level after subtracting 8k. F is integer tensor energy, not a mode index.
    lnD=np.load(base/'logcounts.npy')
    F=np.arange(len(lnD))
    out=[]
    for m in range(limit+1):
        B=2*m+.5+b
        last=int(cap*B)
        assert last<len(lnD)
        z=F[:last+1];logw=lnD[:last+1]+density(B-z,mode)
        mx=logw.max();w=np.exp(logw-mx)
        out.append([mx+np.log(w.sum()),(w@z)/(B*w.sum())])
    return np.array(out).T
def scores(p):
    return np.clip(np.array([p[...,0],p[...,:5].sum(axis=-1),np.maximum(p[...,:5],p[...,::-1][...,:5]).sum(axis=-1)]).T,0,1)
def window(limit,b,Q):
    # Half-line normalized Hermite integral, as in Step 22.
    u0=np.sqrt(2)*np.pi**(-.25)*np.exp(-Q*Q/2)
    from math import erf
    val=erf(Q);z=[val];prev=0.
    for n in range(1,2*limit+b+1):
        u=np.sqrt(2/n)*Q*u0-np.sqrt((n-1)/n)*prev
        val-=u*u0/np.sqrt(2*n);z.append(val);prev,u0=u0,u
    return np.array(z[b::2])
def scan(logw,b,Q=None,d=8):
    # Rows are upper limits J. Two rules restrict j or m=j-dk respectively.
    j=np.arange(len(logw))
    s=j[:,None]-d*K
    f=np.ones(len(j)+9*d) if Q is None else window(len(j)-1+9*d,b,Q)
    assert np.min(f)>0
    logZ=np.logaddexp.accumulate(logw)
    def distribution(x):
        y=x+np.log(C)
        z=np.exp(y-y.max(axis=1)[:,None]);return z/z.sum(axis=1)[:,None]
    x=np.logaddexp.accumulate(logw[:,None]+np.log(f[j[:,None]+d*K]),axis=0)
    p=distribution(x)
    # Reuse the same partial sums with shifted endpoint.
    y=x[s.clip(min=0),K];y[s<0]=-np.inf
    return scores(distribution(y)),scores(p)
def canonical(beta,gap=16,weight=1):
    p=expit(-gap*beta*weight)
    return scores(C*p[...,None]**K*(1-p[...,None])**(9-K))
def main():
    rows=[];curves=[];thresholds=[]
    for b in (0,1):
        for mode in ('flat','power','photon'):
            for cap in (0,.01,.1,1):
                logw,frac=background(b,mode,cap)
                cum=np.logaddexp.accumulate(logw)
                mean=np.zeros(L+1)
                for i in range(L+1):
                    a=np.exp(logw[i]-cum[i]);mean[i]=(1-a)*mean[i-1]+a*frac[i]
                for Q in (None,.08,1.):
                    G,B=scan(logw,b,Q)
                    if Q is None:assert np.max(abs(B[:,2]-.5))<5e-12
                    for lim in (76,128,168,256,512,1024,2048,4096):
                        rows.append(dict(boundary=b,density=mode,cap=cap,Q=Q if Q else 'any',J=lim,
                          total_blank=G[lim,0],total_majority=G[lim,1],total_best=G[lim,2],
                          bath_blank=B[lim,0],bath_majority=B[lim,1],bath_best=B[lim,2]))
                    if b==0 and Q is None:
                        for i in range(76,L+1,4):
                            curves.append(dict(density=mode,cap=cap,J=i,total=G[i,2],bath=B[i,2],bath_wave_fraction=mean[i]))
                if b==0:
                    for d in (1,2,4,8,12):
                        g,h=scan(logw,b,None,d)
                        thresholds.append(dict(density=mode,cap=cap,gap=2*d,J76=g[76,2],J4096=g[-1,2],bath4096=h[-1,2]))
    save('cutoffs.csv',rows);save('curves.csv',curves);save('gaps.csv',thresholds)
    save('smooth.csv',[dict(beta=i/1000,weight=w,blank=a,accuracy=c) for w in [0,.25,.5,.75,1] for i in range(1,201) for a,_,c in [canonical(i/1000,weight=w)]])
    beta=brentq(lambda x:canonical(x)[1]-.99,0,1)
    print('beta threshold for 99%',beta,'per-bit one',expit(-16*beta),'all blank',canonical(beta)[0])
    for r in curves:
        if r['J'] in [76,4096]:print(r['density'],r['cap'],r['J'],round(r['total'],10),round(r['bath_wave_fraction'],6))
if __name__=='__main__':main()
