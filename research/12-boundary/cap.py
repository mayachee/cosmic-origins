"""Step 12. Smooth product cap and nearby Lorentzian histories, in flux units."""
import numpy as np
from pathlib import Path
import csv
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
root=Path(__file__).resolve().parent
lam=31/40
n=np.array([2,4,6,8])
a=(n/3)**2
chosen=np.array([1,1,1,-1])
def roots(L,b=a,signs=chosen):
    return (1+signs*np.sqrt(np.maximum(0,1-8*b*L)))/(4*b)
def balance(L,b=a,signs=chosen):
    return 4*L+np.sum(b*roots(L,b,signs)**2)
end=1/(8*a.max())
K=brentq(lambda L:balance(L)-lam,0,end,xtol=1e-17)
k=np.sqrt(K)
x0=roots(K)
w=a*x0*x0
v=w.min()/w
M=np.diag(4*w-2*K)-np.outer(np.ones(4),w)
b0=-.5*np.log(x0)
# Outgoing three-direction fixed point from the three compact fluxes.
L3=brentq(lambda L:balance(L,a[:3],chosen[:3])-lam,0,.018,xtol=1e-17)
x3=np.r_[roots(L3,a[:3],chosen[:3]),0.]
h3=np.sqrt(L3/3)
def save(name,rows):
    with (root/name).open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=rows[0].keys())
        out.writeheader();out.writerows(rows)
def initial(eps,p=v):
    # H=0 on the starting slice. Correct only the fourth radius at O(eps^2).
    h=k*eps*p
    kinetic=2*h.sum()**2-h@h
    b=b0.copy()
    z=x0[3]
    rad=(1-2*a[3]*z)**2+4*a[3]*kinetic
    xx=z-2*kinetic/(np.sqrt(rad)+1-2*a[3]*z)
    assert xx>0
    b[3]=-.5*np.log(xx)
    return np.r_[b,-np.log(k),h,0.]
def rhs(t,y):
    x=np.exp(-2*y[:4]);h=y[5:9];H=y[9];theta=H+2*h.sum()
    L=(lam-a@(x*x))/4
    return np.r_[h,H,L+2*a*x*x-x-theta*h,L-theta*H]
def stop(t,y):return y[9]+2*y[5:9].sum()+2
stop.terminal=True
stop.direction=-1
def run(eps,p=v,method='DOP853',tol=2e-11,finish=420.):
    sol=solve_ivp(rhs,[0,finish],initial(eps,p),method=method,rtol=tol,atol=tol*.01,events=stop,dense_output=True)
    assert sol.success
    y=sol.y;x=np.exp(-2*y[:4]);h=y[5:9];H=y[9];theta=H+2*h.sum(0)
    residual=.5*(theta**2-H**2-2*(h*h).sum(0))+(x-a[:,None]*x*x).sum(0)-lam
    diff=np.abs(np.r_[x[:,-1]-x3,h[:,-1]-[0,0,0,h3],H[-1]-h3]).max()
    state='contracts' if sol.status else 'three' if diff<1e-6 else 'unclassified'
    return sol,dict(eps=eps,outcome=state,stop_time=sol.t[-1],max_error=abs(residual).max(),max_fixed_point_error=diff,
                    max_monotonicity_violation=max(0,np.diff(h.sum(0)*np.exp(-y[4])).max()))
if __name__=='__main__':
    print('K k R',K,k,1/np.sqrt(x0))
    print('endpoint',balance(end),'other sign upper',balance(end)-np.sqrt(1-a[2]/a[3])*(1/(4*a[2])-1/(4*a[3])))
    print('M eigenvalues',np.linalg.eigvals(M),'mode',v)
    print('L3 H3 small radii',L3,h3,1/np.sqrt(x3[:3]))
    assert np.allclose(M@v,-2*K*v)
    assert balance(0)<lam<balance(end)
    assert balance(end)-np.sqrt(1-a[2]/a[3])*(1/(4*a[2])-1/(4*a[3]))<lam
    summary=[];traces=[]
    for sign in [-1,1]:
        for size in [.1,.01,.001,.0001,.00001,.000001]:
            eps=sign*size
            sol,r=run(eps);summary.append(r)
            print(eps,r['outcome'],r['stop_time'],r['max_error'],r['max_monotonicity_violation'])
            for t in np.linspace(0,sol.t[-1],401):
                y=sol.sol(t)
                traces.append(dict(eps=eps,t=t,flat=np.exp(y[4]),**{f'R{i+1}':np.exp(y[i]) for i in range(4)},P=y[5:9].sum(),H=y[9],theta=stop(t,y)-2))
    save('mode-test.csv',summary)
    save('traces.csv',traces)
