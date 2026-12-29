"""Direct Hamiltonian simulation, independently of the cursor spectral formula."""
import itertools, math
import numpy as np
from scipy.linalg import expm
from readout import marked, bias, visibility, amplitude, WEAK, copies
from functools import reduce, lru_cache
import mpmath as mp
def kron(*args):return reduce(np.kron,args)
def check(a,b):
    e=np.max(abs(np.asarray(a)-b))
    assert e<2e-12,e
    return float(e)

@lru_cache(None)
def dynamics(d,L,t,gap):
    # Basis order = cursor, signal, reference, pointer. Pointer 0 is blank.
    I=np.eye(2*d)
    P=[]
    for s in [1,-1]:
        B=(I[:,1:d]+s*I[:,d:2*d-1])/np.sqrt(2)
        P.append(B@B.T)
    P.append(I-P[0]-P[1])
    W=np.zeros((8*d,8*d))
    for i,p in enumerate(P,1):
        swap=np.eye(4)
        swap[[0,i]]=swap[[i,0]]
        W+=kron(p,swap)
    check(W.T@W,np.eye(8*d))
    bare=kron(np.diag(gap*(np.arange(2*d)//d+np.arange(2*d)%d)),np.eye(4))
    check(W@bare,bare@W)
    hop=np.eye(L,k=-1)
    hop[1,0]=0
    A=kron(hop,np.eye(8*d))+kron(np.eye(L)[[1]].T@np.eye(L)[[0]],W)
    H=kron(np.eye(L),bare)-A-A.T
    U=expm(-1j*t*H)[:,:8*d:4].reshape(L,2*d,4,2,d)
    return U

def effects(d,L,t,gap,phi,kind):
    U=dynamics(d,L,t,gap)
    n=np.arange(d)
    r=np.ones(d) if kind=='uniform' else np.sin(np.pi*(n+1)/(d+1))
    r=r/np.linalg.norm(r)*np.exp(1j*n*phi)
    rho=np.outer(r,r.conj())
    if kind=='mixed':rho=np.diag(rho.diagonal())
    E=np.einsum('abmin,abmjk,kn->mij',U.conj(),U,rho,optimize=True)
    check(E.sum(0),np.eye(2))
    return E

err=0
runs=0
for d,L,t in [(1,2,1.1),(2,3,.53),(3,5,2.7),(4,4,4.3),(4,2,np.pi)]:
    for kind in ['sine','mixed','uniform']:
        for phis in [(0,0,0),(.5,-.24,1.7),(.3,.1,.4)]:
            E=[effects(d,L,t,w,p,kind) for w,p in zip([.9,1.2,1.7],phis)]
            M=np.array([kron(*ms) for ms in itertools.product(*E)])
            outcomes=np.array(list(itertools.product(range(4),repeat=3)))
            decode=np.prod(np.array([0,1,-1,0])[outcomes],axis=1)
            for x in [1.,.3,WEAK]:
                pp=[]
                for sign in (1,-1):
                    psi=np.zeros(8)
                    psi[[0,7]]=[1,sign*x]
                    psi/=np.linalg.norm(psi)
                    prob=(psi@M@psi).real
                    check(prob.sum(),1)
                    assert prob.min()>-1e-13
                    err=max(err,check(prob[(outcomes!=0).all(axis=1)].sum(),marked(L,t)))
                    pp.append(prob)
                actual=(pp[0]-pp[1])@decode/4
                err=max(err,check(actual,bias(x,d,kind,sum(phis),marked(L,t))))
                check(abs(actual),np.sum(abs(pp[0]-pp[1]))/4)
                runs+=1
print(runs,'parameter sets, two signs and 64 pointer outcomes each. Max absolute bias or marks error',err)
for d in range(1,65):
    T=np.eye(d,k=1)/2
    check(np.linalg.eigvalsh(T+T.T)[-1],visibility(d))
t=np.linspace(-30,30,3001)
check(amplitude(2,t),np.cos(t))
check(amplitude(128,t),amplitude(0,t))
check(marked(8,t),marked(8,-t))
with mp.workdps(70):
    for x0 in [WEAK,.3,1]:
        x=mp.mpf(str(x0))
        n=copies(x0)
        r=(1-x*x)/(1+x*x)
        def success(k):return (1+mp.sqrt(1-r**(2*k)))/2
        assert success(n-1)<mp.mpf('.95')<=success(n)
print('PASS. Energy commutators, unitarity, optimal reference spectra d=1..64, L=2 echo, time reversal, L=128 vs half-line, copy thresholds.')
