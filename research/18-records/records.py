"""Step 18. Internal records in the closed, encoded Step 17 state."""
from pathlib import Path
from functools import lru_cache
import csv
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import gammaln, logsumexp
from scipy.integrate import quad_vec
from scipy.stats import binom
root=Path(__file__).parent
def save(name,rows):
    with (root/name).open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=rows[0].keys())
        out.writeheader();out.writerows(rows)
def overlap(m):
    # 2 integral_0^infinity psi_m psi_(m+1) dx, by Wronskian at 0
    k=m//2
    even_sq=np.exp(gammaln(2*k+1)-2*gammaln(k+1)-k*np.log(4)-.5*np.log(np.pi))
    return np.where(m%2==0,np.sqrt(2*(2*k+1)),(2*k+1)/np.sqrt(k+1))*even_sq
@lru_cache(None)
def state(M,g):
    j=np.arange(M+1)
    down=np.sqrt(2*j[1:]*(2*j[1:]-1))
    off=-.5*g*np.sqrt((M+1-j[1:])/M)*down
    vals,vec=eigh_tridiagonal(2.*j,off,select='i',select_range=(0,1))
    v=vec[:,0]*np.sign(vec[0,0])
    err=np.max(abs((2*j-vals[0])*v+np.r_[off*v[1:],0]+np.r_[0,off*v[:-1]]))
    assert err<1e-10
    n=(v*v)@(2*j)
    c=(down*v[1:]*v[:-1])@overlap(M-j[1:])
    assert c*c<=n*(n+1)+1.e-12
    return v,dict(M=M,g=g,energy=vals[0],gap=vals[1]-vals[0],n=n,c=c,qp=2*c,det=(1+2*n)**2-4*c*c,residual=err)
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
    return block
@lru_cache(None)
def contrast():
    r=local()
    D=r-r.conj()
    ev,U=np.linalg.eigh(D)
    sign=(U*np.sign(ev)*(abs(ev)>1e-13))@U.conj().T
    c=np.sum(abs(ev))/2
    assert abs(np.trace(r@sign)-c)<1.e-12 and abs(np.trace(r.conj()@sign)+c)<1.e-12
    return float(c)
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
def logchoose(n,r):
    return gammaln(n+1.)-gammaln(r+1.)-gammaln(n-r+1.)
def split(N,h,J,r):
    # amplitude matrix for positive group. Schmidt rows are Dicke states
    # of an r-site fragment, columns are Dicke states on the complement.
    x,p,err=ground(N,h,J)
    keep=np.flatnonzero(p>1e-26)
    k=np.arange(keep[0],keep[-1]+1)
    assert p[p<=1e-26].sum()<1.e-20
    counts=np.arange(r+1)
    logH=logchoose(r,counts)[None,:]+logchoose(N-r,k[:,None]-counts[None,:])-logchoose(N,k)[:,None]
    logH-=logsumexp(logH,axis=1)[:,None]
    H=np.exp(logH)
    return k,p[k]/p[k].sum(),H
def amplitude(N,h,J,r):
    k,w,H=split(N,h,J,r)
    M=np.zeros((r+1,k[-1]-k[0]+r+1))
    j=np.arange(r+1)
    M[j[None,:],k[:,None]-k[0]+r-j[None,:]]=np.sqrt(H*w[:,None])
    return M
def channel(r,alpha):
    # Probability of l reported minus signs given j actual minus signs
    # evaluate a polynomial by a discrete Fourier transform
    z=np.exp(2j*np.pi*np.arange(r+1)/(r+1))
    e=(1-alpha)/2
    j=np.arange(r+1)[:,None]
    g=(e+(1-e)*z)**j*(1-e+e*z)**(r-j)
    T=np.fft.fft(g,axis=1).real/(r+1)
    assert T.min()>-2.e-12 and np.max(abs(T.sum(axis=1)-1))<1e-11
    T=np.maximum(T,0)
    return T/T.sum(axis=1)[:,None]
def binary(vals):
    mid=len(vals)//2
    error=vals[mid:].sum()
    bc=np.sqrt(vals*vals[::-1]).sum()
    return error,bc
def readout(N,h,J,r,exact=False):
    assert r%2
    k,w,H=split(N,h,J,r)
    p=w@H
    t=channel(r,contrast())
    q=p@t
    e,bc=binary(p); f,fb=binary(q)
    # For each k, its majority error after noisy reads.
    # Equal prior for the two groups gives posterior E[m | positive vote].
    vote=1-2*t[:,(r+1)//2:].sum(axis=1)
    m=1-2*k/N
    post=(m*w)@(H@vote)
    ez=(m*w)@(H@np.sign(r-2*np.arange(r+1)))
    row=dict(N=N,J=J,h=h,fragment=r,blocks=N//r,tag_error=e,tag_overlap_bound=bc,field_error=f,
             field_overlap_bound=fb,tag_posterior_m=ez,field_posterior_m=post,
             site_coherence='',optimal_site_error='')
    if exact:
        A=amplitude(N,h,J,r)
        rho=A@A.T
        P=rho[::-1,::-1]
        # U has same Gram matrix as A. Trace norm of U.T X U equals root fidelity.
        v,V=np.linalg.eigh(rho)
        U=V*np.sqrt(np.maximum(v,0))
        coherence=np.linalg.svd(U.T@U[::-1],compute_uv=False).sum()
        eopt=.5-.25*abs(np.linalg.eigvalsh(rho-P)).sum()
        assert coherence<=bc+5.e-8 and eopt<=e+1e-11
        row.update(site_coherence=coherence,optimal_site_error=max(0,eopt))
    return row
if __name__=='__main__':
    print('D, single mode accuracy',contrast(),(1+contrast())/2,flush=True)
    N=65535
    rows=[]
    for j,h in [(1,.5),(0,1.)]:
        for r in [1,3,5,7,9,11,15,21,31,51,75,101,151,201,251,301,351,401,501,601,701,801,1001]:
            a=readout(N,h,j,r,r<=15)
            rows.append(a)
            print(j,r,*[round(float(a[k]),8) for k in ['tag_error','tag_overlap_bound','field_error','field_overlap_bound','field_posterior_m']],flush=True)
    save('fragments.csv',rows)
