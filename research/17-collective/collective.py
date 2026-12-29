"""Finite parity-even collective ground state with Step 16 field records."""
from gravity import catalogue, Kref, evolve, root, save
from field import mode
from pair import state,delta
import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import eigh_tridiagonal
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
from scipy.stats import binom
@lru_cache(None)
def local():
    M=32;v,d=state(M,1/3)
    def integrand(p):
        h=np.empty(M+1);h[0]=np.pi**(-.25)*np.exp(-p*p/2);h[1]=np.sqrt(2)*p*h[0]
        for m in range(1,M):
            h[m+1]=np.sqrt(2/(m+1))*p*h[m]-np.sqrt(m/(m+1))*h[m-1]
        w=v*((-1j)**np.arange(M+1)*h)[::-1]
        return 2*np.outer(w,w.conj())
    block,err=quad_vec(integrand,0,np.inf,epsabs=1e-12,epsrel=1e-12)
    assert abs(np.trace(block)-1)<1e-12 and np.linalg.eigvalsh(block).min()>-1e-12
    assert np.allclose(block.real,np.diag(v*v),atol=1e-12)
    a=np.diag(np.sqrt(np.arange(1,2*M+3)),1)
    Q=a+a.T;P=1j*(a.T-a)
    rho=np.zeros_like(P)
    rho[:2*M+1:2,:2*M+1:2]=block
    eye=np.eye(len(P))
    mats=np.array([Q@Q-eye,P@P-eye,(Q@P+P@Q)/2])
    data=[]
    for sign,r in [('positive',rho),('negative',rho.conj())]:
        mu=np.array([np.trace(r@k).real for k in mats])
        assert np.max(abs(mu-delta(sign)))<1e-12
        V=np.array([[np.trace(r@i@j).real for i in mats] for j in mats])-np.outer(mu,mu)
        data.append((mu,V))
    return data
def stats(item):
    z=mode(np.sqrt(Kref/item['K']),0)
    I,J,C=z.y[4:,-1];w=np.array([I,J,2*C])
    return [(w@m,w@v@w) for m,v in local()]
@lru_cache(None)
def ground(N,h,J=1.):
    # N odd, spin-flip even. Fold k and N-k onto k=0..(N-1)/2.
    assert N%2==1 and N>=3 and h>0
    k=np.arange((N+1)//2,dtype=float)
    diag=-J/(2*N)*(N-2*k)**2
    off=-h*np.sqrt((N-k)*(k+1))
    diag[-1]+=off[-1]
    e,U=eigh_tridiagonal(diag,off[:-1],select='i',select_range=(0,0))
    a=U[:,0]
    error=np.linalg.norm((diag-e[0])*a+np.r_[0,off[:-1]*a[:-1]]+np.r_[off[:-1]*a[1:],0])/N
    assert error<5e-12 and abs(a@a-1)<1e-11
    m=1-2*k/N
    return m,a**2,error
def analyze(N,h,J,st):
    x,p,err=ground(N,h,J)
    (u,v),(w,y)=st
    A=(w+u)/2;B=(w-u)/2
    b=x@p
    s=(x-b)**2@p
    def calc(m,vm):
        mean=A-B*m
        var=((1+m)*v+(1-m)*y)/(2*N)+B*B*vm
        return mean,np.sqrt(var)
    pp,ps=calc(b,s);mm,ms=calc(-b,s);aa,ass=calc(0,s+b*b)
    assert abs(ass**2-((ps**2+ms**2)/2+B**2*b*b))<1e-13
    return dict(N=N,J=J,h=h,order=b,order_sd=np.sqrt(s),critical=A/B,branch_mean=pp,branch_sd=ps,
        ratio=ps/abs(pp),opposite_mean=mm,opposite_sd=ms,all_mean=aa,all_sd=ass,
        weight_helpful=round(float(p[x>A/B].sum()/2),12),eigen_residual=err)
def job(arg):
    r,b=arg
    st=stats(r)
    record=analyze(65535,.5,1.,st)
    return dict(rank=r['rank'],flux=r['flux'],**record,**evolve(r,noise=(1-b)/2))
def pack(N,h,st):
    data=analyze(N,h,1.,st)
    r=catalogue()[0]
    sol=evolve(r,noise=(1-data['order'])/2)
    return dict(**data,**sol)
if __name__=='__main__':
    cat=catalogue();st=stats(cat[0])
    print('One field (mean,variance)',st,flush=True)
    rows=[analyze(N,h,J,st) for J,h in [(0,1.),(1.,.25),(1.,.5),(1.,.75),(1.,.8),(1.,.85),(1.,1.),(1.,1.25)]
        for N in [7,15,31,63,127,255,511,1023,2047,4095,8191,16383,32767,65535]]
    save('scaling.csv',rows)
    for r in rows:
        if r['N']==65535:print(r['J'],r['h'],r['order'],r['branch_mean'],r['branch_sd'],r['ratio'],r['all_sd'],r['weight_helpful'],flush=True)
    b=analyze(65535,.5,1.,st)['order']
    with ProcessPoolExecutor(max_workers=4) as pool:
        evals=list(pool.map(job,[(r,b) for r in cat]))
    save('geometries.csv',evals)
    print('outcomes',Counter(r['outcome'] for r in evals),'max constraint',max(r['max_constraint'] for r in evals),flush=True)
    print('ratio range',min(r['ratio'] for r in evals),max(r['ratio'] for r in evals),flush=True)
