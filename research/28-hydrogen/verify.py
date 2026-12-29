"""Independent finite-state chain with a switching radiation source."""
from hydrogen import *
import mpmath as mp
mp.mp.dps=46

def joint(z,eps,m,T):
    # Column generator, source order + then -, atomic order singlet, x, y, z
    n=mp.mpf(1)/mp.expm1(mp.mpf('.068')/(mp.mpf('2.725')*(1+z)))
    a=mp.mpf('2.85e-15')*31557600
    Q=mp.zeros(8)
    for offset,s in [(0,1),(4,-1)]:
        for i,direction in enumerate([-1,1,0],1):
            occ=n*(1+s*mp.mpf(str(eps))*direction/5)
            Q[offset+i,offset]=a*occ
            Q[offset,offset+i]=a*(1+occ)
            for j in range(1,4):
                if i!=j:Q[offset+j,offset+i]=a*(1+n)*m/3
        for i in range(4):
            Q[4-offset+i,offset+i]=mp.mpf(1)/(2*T)
    for j in range(8):Q[j,j]=-sum(Q[:,j])
    K=Q.copy()
    for j in range(8):K[7,j]=1
    pi=mp.lu_solve(K,mp.matrix([0]*7+[1]))
    assert min(pi)>0 and mp.norm(Q*pi)<mp.mpf('1e-40')
    return Q,pi

s=mp.matrix([1]*4+[-1]*4)
d=mp.matrix([0,-1,1,0]*2)
def score(Q,pi,h):
    P=mp.expm(Q*h)
    past=mp.fdot(d,P*mp.matrix([p*v for p,v in zip(pi,s)]))
    future=mp.fdot(s,P*mp.matrix([p*v for p,v in zip(pi,d)]))
    return np.array([float(past),float(future)])

def run():
    err=0
    count=0
    for z,m,T in [(50,0,10000),(30,1,1000),(100,4,50000),(75,0,5000)]:
        n,tau,D=model(z,1e-5,m)
        Q,pi=joint(z,1e-5,m,T)
        J=Q*mp.diag(pi)
        Qrev=J.T*mp.diag([1/p for p in pi])
        assert max(abs(v) for v in J-J.T)>0
        for h in [0,peak(tau,T),5000,10000,20000]:
            exact=score(Q,pi,h)
            approx=D*np.array(curve(h,tau,T))
            err=max(err,max(abs(exact-approx))/D)
            count+=1
            assert np.max(abs(score(Qrev,pi,h)-exact[::-1]))<1e-35
            if h:assert exact[0]>exact[1]>0
            if z==50 and h==5000:print('8-state past and future at 5000 yr',exact)
    Q,pi=joint(50,0,0,10000)
    assert max(abs(x) for x in Q*mp.diag(pi)-(Q*mp.diag(pi)).T)<1e-42
    assert max(abs(score(Q,pi,5000)))<1e-40
    print(count,'full stationary comparisons. Max absolute difference relative to steady linear scale',err)
    assert err<1e-9
    # Angular weights for unpolarized transverse radiation
    u,w=np.polynomial.legendre.leggauss(32)
    phi=2*np.pi*np.arange(64)/64
    X=np.outer(1-u*u,np.cos(phi)**2)
    Y=np.outer(1-u*u,np.sin(phi)**2)
    for L,c in [(X,-.2),(Y,.2),(1-X-Y,0)]:
        b=np.sum(w[:,None]*(1-L)*(X-Y))/np.sum(w[:,None]*(1-L))
        assert abs(b-c)<1e-14
    for q in [.001,.1,1-1e-9,1,1+1e-9,4,25]:
        k=peak(q,1)
        assert curve(k,q,1)[0]>max(curve(k*.99,q,1)[0],curve(k*1.01,q,1)[0])
    print('PASS. Angular weights, stationarity, zero forcing, reversed chain, peak and equal timescales.')
if __name__=='__main__':run()
