"""Step 14. Same state-difference homogeneous truncation as Step 13."""
from field import parameters, cap_slope, cov, quad, save, root
import numpy as np
from functools import lru_cache
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from scipy.linalg import helmert
lam,_,Kref,*_=parameters()
B=helmert(4).T
flux={3:(2,4,6,8),5:(2,4,5,5),7:(2,3,3,3),9:(2,2,2,2)}
@lru_cache(None)
def setup(d):
    N=(9-d)//2
    a=(np.array((2,4,7,7) if d==1 else flux[d])/3)**2
    signs=np.array([1]*N+[-1]*(4-N))
    def get(b,limit):
        def x(L):return (1+signs[:len(b)]*np.sqrt(np.maximum(1-8*b*L,0)))/(4*b)
        L=brentq(lambda L:4*L+b@x(L)**2-lam,0,limit,xtol=1e-17)
        return L,x(L)
    K,x0=get(a,1/(8*a.max()))
    L,x=(K,x0.copy()) if d==1 else get(a[:N],.1/a[:N].max()) if N else (lam/4,[])
    H=np.sqrt(L/d)
    target=np.r_[x,np.zeros(4-N),np.zeros(N),np.full(5-N,H)]
    mu=np.sqrt(Kref/K)
    return N,a,K,x0,mu,cap_slope(mu,0),target
def spectrum(d):
    N,a,K,x,mu,D,target=setup(d)
    m=B.T@np.diag(4-2*x/K)@B
    e,Q=np.linalg.eigh(m)
    assert np.allclose((np.diag(4-2*x/K)+np.outer(np.ones(4),a*x*x/K))@B,B@m)
    return e,B@Q
def run(d,v,eps,eta=1e-4,method='DOP853',tol=3e-11,finish=550,phi=np.pi/2,history=False):
    N,a,K,x0,mu,D,target=setup(d)
    k=np.sqrt(K)
    g=cov(.2,phi)
    def stress(f,b,q,c):
        V=eta*K*quad(b,c,g)
        W=eta*Kref*quad(f,q,g)
        return (V+W)/2,(V-W)/2
    q0=[1/np.sqrt(2*D),0.,0.,np.sqrt(D/2)]
    rho,p=stress(*q0)
    x=x0.copy()
    s=1-2*a[-1]*x[-1]
    first=N if N<4 else 2
    dr=rho/(4-first)
    x[first:]+=2*dr/(s+np.sqrt(s*s-4*a[-1]*dr))
    assert abs(np.sum(v))<1e-12 and abs(v@v-1)<1e-12
    xx=x*np.exp(-2*eps*v)
    # Apply a common scale to x. Solve W*u^2 - X*u + lambda + rho=0 near u=1.
    X=sum(xx); W=a@(xx*xx)
    disc=X*X-4*W*(lam+rho)
    if disc<=0:raise ValueError('no nearby constrained start')
    u=2*(lam+rho)/(X+np.sqrt(disc))
    y0=np.r_[-.5*np.log(u*xx),-np.log(k),np.zeros(5),q0,0.,0.]
    def rhs(t,y):
        h=y[5:9];H=y[9]
        f,b,q,c=y[10:14]
        rho,p=stress(f,b,q,c)
        X=np.exp(-2*y[:4]);theta=H+2*sum(h)
        L=(lam-a@(X*X)+(rho-p)/2)/4
        out=np.empty(16)
        out[:5]=y[5:10];out[5:9]=L+2*a*X*X-X-theta*h;out[9]=L-theta*H
        out[10:14]=k*b,-theta*b-k*mu*mu*f,k*c,-theta*c-k*mu*mu*q
        out[14:]=np.exp(-y[4])*np.array([(rho+p)/2,h@h])
        return out
    def stop(t,y):return y[9]+2*sum(y[5:9])+2
    stop.terminal=True;stop.direction=-1
    z=solve_ivp(rhs,[0,finish],y0,method=method,rtol=tol,atol=tol*.01,events=stop,dense_output=history)
    assert z.success
    y=z.y;X=np.exp(-2*y[:4]);h=y[5:9];H=y[9];P=h.sum(0);theta=H+2*P
    rho,p=stress(*y[10:14])
    err=(theta**2-H**2-2*(h*h).sum(0))/2+(X-a[:,None]*X**2).sum(0)-lam-rho
    drift=P*np.exp(-y[4])+y[14]+y[15]
    distance=np.max(abs(np.r_[X[:,-1],y[5:10,-1]]-target))
    result='contract' if z.status else 'target' if distance<1e-6 else 'other'
    row=dict(d=d,eps=eps,eta=eta,outcome=result,t_end=z.t[-1],distance=distance,scale=u,
             constraint=max(abs(err)),balance=max(abs(drift)),**{f'v{i+1}':w for i,w in enumerate(v)})
    if history:return row,z
    return row
def directions():
    # All vertices, edge midpoints and face centers of a cube projected onto the unit sphere in R^3
    from itertools import product
    return np.array([B@v/np.linalg.norm(v) for v in product([-1.,0.,1.],repeat=3) if any(v)])
if __name__=='__main__':
    for d in flux:
        e,q=spectrum(d);v=q[:,-1]
        print(d,e,flush=True)
        for eps in [0,1e-7,1e-5,1e-4,1e-3]:
            r=run(d,v,eps)
            print(eps,r['outcome'],round(r['t_end'],3),r['constraint'],flush=True)
