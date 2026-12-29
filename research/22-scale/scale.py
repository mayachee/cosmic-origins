"""Closed radiation FLRW oscillator with a finite conformal matter spectrum."""
import numpy as np, csv, json
from math import comb, log2
from pathlib import Path
from scipy.integrate import cumulative_simpson,quad
from scipy.special import erf
from scipy.optimize import minimize_scalar
root=Path(__file__).resolve().parent
def save(name,rows):
    with open(root/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def counts(m=96,d=8):
    a=np.zeros((10,m+9*d+1))
    for k in range(10):
        a[k,d*k:d*k+m+1]=[comb(9,k)*comb(m,l) for l in range(m+1)]
    return a
def ensemble(a,prior):
    M=a.copy()
    if prior=='levels':M/=a.sum(axis=0)
    elif prior=='cut':M[:,77:]=0
    elif prior!='states':raise ValueError
    return M/M.sum()
def waves(q,N):
    q=np.atleast_1d(q)
    u=np.empty((N+1,len(q)))
    u[0]=np.sqrt(2)*np.pi**(-.25)*np.exp(-q*q/2)
    u[1]=np.sqrt(2)*q*u[0]
    for i in range(2,len(u)):
        u[i]=np.sqrt(2/i)*q*u[i-1]-np.sqrt((i-1)/i)*u[i-2]
    return u
def metrics(w):
    p=w/w.sum(axis=0)
    return np.array([p[0],p[:5].sum(axis=0),np.maximum(p[:5],p[::-1][:5]).sum(axis=0)])
def cumulative(q,u):
    # normalized half-oscillator CDF via integrated Hermite recurrence
    F=np.empty_like(u);F[0]=erf(q)
    for n in range(1,len(u)):F[n]=F[n-1]-u[n]*u[n-1]/np.sqrt(2*n)
    return F
def near_zero(j,b):
    return np.array([comb(2*i,i)/4**int(i)*(2*i+1 if b else 1) for i in range(j)])
def summary(M,a):
    D=a.sum(axis=0);p=M.sum(axis=0);r=p>0
    return (np.log2(a.sum())-sum(p[r]*np.log2(D[r]/p[r]))).clip(0)
def lab():
    data={};out=[];controls=[];windows=[]
    q=np.arange(1,1001)/1000
    U=waves(q,337);F=cumulative(q,U)
    for d in [0,1,4,8,12]:
        a=counts(d=d)
        for prior in ['states','levels','cut']:
            M=ensemble(a,prior);allv=metrics(M.sum(axis=1))
            controls.append(dict(d=d,prior=prior,deficit=summary(M,a),blank=allv[0],majority=allv[1],best=allv[2]))
            for b in [0,1]:
                j=a.shape[1];key=f'{prior}{b}'
                u=waves(q,2*j-1) if d>8 else U[:2*j]
                f=cumulative(q,u) if d>8 else F[:2*j]
                Z=metrics(M@near_zero(j,b))
                w=M@(u[b::2]**2)
                c=M@f[b::2]
                point=metrics(w);window=metrics(c)
                # At d=8 refine narrow point peaks on small cells around sampled maxima.
                if d==8:
                    def at(x):
                        return metrics(M@(waves(x,337)[b::2,0]**2))
                    i=int(point[2].argmax())
                    opt=minimize_scalar(lambda x:-at(x)[2],bounds=(max(1e-9,q[i]-.002),min(1,q[i]+.002)),method='bounded',options={'xatol':1e-13})
                    data[key]=dict(all=allv.tolist(),deficit=float(summary(M,a)),zero=Z.tolist(),
                         point=point.T.round(10).tolist(),window=window.T.round(10).tolist(),
                         mass=c.sum(axis=0).round(14).tolist())
                    for ix in [0,9,49,79,99,159,199,499,999]:
                        windows.append(dict(prior=prior,b=b,Q=q[ix],selection_probability=c[:,ix].sum(),
                             blank=window[0,ix],majority=window[1,ix],best=window[2,ix]))
                out.append(dict(d=d,prior=prior,b=b,blank_limit=Z[0],majority_limit=Z[1],best_limit=Z[2],
                        point_best_sample=point[2].max(),point_blank_sample=point[0].max(),
                        cumulative_best_sample=window[2].max(),cumulative_blank_sample=window[0].max(),
                        refined_q=opt.x if d==8 else '',refined_best=-opt.fun if d==8 else ''))
    save('scans.csv',out);save('priors.csv',controls);save('windows.csv',windows)
    (root/'lab-data.json').write_text(json.dumps(data,separators=(',',':')))
def truncations():
    rows=[];a=counts()
    for n in range(201):
        w=a[:,:n+1].sum(axis=1);r=metrics(w)
        rows.append(dict(last_level=n,retained=w.sum()/a.sum(),blank=r[0],majority=r[1],best=r[2]))
    save('cutoff.csv',rows)
if __name__=='__main__':lab();truncations()
