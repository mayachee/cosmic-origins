"""Real pair conversion Hamiltonian restricted to N_a + 2 N_b = 2M."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import gammaln
from field import save
from functools import lru_cache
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
def delta(kind,M=32,g=1/3):
    _,d=state(M,g)
    s=2*d['n'];c=2*d['c']
    return np.array({'positive':[s,s,c],'negative':[s,s,-c],'ignore':[s,s,0.],'position':[s+c,s-c,0.],'other_position':[s-c,s+c,0.]}[kind])
if __name__=='__main__':
    rows=[state(m,g)[1] for m in [1,2,4,8,16,31,32,33,64,128] for g in [0,.1,.2,1/3,.5,.7,.9]]
    save('states.csv',rows)
    print(state(32,1/3)[1])
    print('Max residual',max(r['residual'] for r in rows))
