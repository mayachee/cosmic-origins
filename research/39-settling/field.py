"""Step 39. One-path persistence and a bound for the entire branching process."""
from pathlib import Path
from math import log, exp, expm1, sqrt, pi
from scipy.special import ndtr, log_ndtr
from scipy.integrate import quad
from scipy.linalg import solve_banded
import numpy as np
import csv

base=Path(__file__).resolve().parent
total=46.55831900718434
shared=total-44.26616261303708
H=0.49515792979387957

def bound(a,level=9,step=.002):
    # Each of the selected branches follows one preassigned descendant to the end.
    n=8**level
    s=shared+(level-1)*log(2)
    t=total-s
    assert t>0 and a>=0
    b=sqrt(expm1(2*a*s)/(-expm1(-2*a*t))) if a else sqrt(s/t)
    def kernel(z):
        return exp(-z*z/2+n*log_ndtr(b*z))/sqrt(2*pi)
    estimate=2*quad(kernel,-20,20,points=np.arange(-19,20),epsabs=1.e-80,limit=200)[0]
    # Bound each positive interval by its endpoints. Use survival functions
    # for bin masses to avoid cancellation. Include the full omitted tails.
    z=np.linspace(0,20,round(20/step)+1)
    mass=ndtr(-z[:-1])-ndtr(-z[1:])
    f=np.exp(n*log_ndtr(b*z))
    lo=2*(mass@f[:-1])
    hi=2*(mass@f[1:]+ndtr(-20))+2.**(-n)
    assert lo<=estimate<=hi
    return b,lo,estimate,hi

def evolve(a,L,dx=.04,nsteps=2400,edge=32.):
    """Folded process on [0,edge], upwind-safe centered rates with exponential fitting.
    The reflecting forward process gives |X| density. Absorbing backward
    evolution gives persistence, via odd reflection of sign(X)."""
    m=round(edge/dx)
    x=np.linspace(0,edge,m+1)
    dx=x[1]
    dt=total/nsteps
    v=a*x*(1-x*x/L**2)
    # Fit local forward/backward jump rates to constant drift and D=1/2.
    def bernoulli(y):
        return np.divide(y,np.expm1(y),out=np.ones_like(y),where=y!=0)
    right=.5/dx**2*bernoulli(-2*dx*v)
    left=.5/dx**2*bernoulli(2*dx*v)
    right[0]*=2
    left[0]=0.
    right[-1]=0.
    diag=-(left+right)
    def path(lower,center,upper,y):
        # Crank-Nicolson, two backward Euler half steps at the initial discontinuity.
        z=np.zeros_like(center)
        A=np.array([np.r_[0,upper],center,np.r_[lower,0]])*(dt/2)
        B=-A
        B[1]+=1
        out=np.empty((nsteps+1,len(y)))
        out[0]=y
        solve=lambda rhs:solve_banded((1,1),B,rhs,check_finite=False)
        out[1]=solve(solve(y))
        for i in range(1,nsteps):
            q=out[i]
            rhs=(1+A[1])*q
            rhs[1:]+=A[2,:-1]*q[:-1]
            rhs[:-1]+=A[0,1:]*q[1:]
            out[i+1]=solve(rhs)
        return out
    density=path(right[:-1],diag,left[1:],np.eye(1,m+1)[0])
    assert np.max(abs(density.sum(axis=1)-1))<1e-8
    surv=path(left[2:],diag[1:],right[1:-1],np.ones(m))
    P=np.einsum('ij,ij->i',density[:,1:],surv[::-1])
    # For a continuous trajectory the endpoint alone always counts as settled.
    P[-1]=1.
    times=np.linspace(0,total,nsteps+1)
    assert np.min(np.diff(P))>-1e-6
    return times,P,density[:,-10:].sum(1).max()

def main():
    with open(base/'bounds.csv','w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['alpha','level','beta','lower_on_envelope','envelope','upper_on_envelope'])
        for a in [.01,.03,.05,.08,.10]:
            for level in [3,6,9]:
                row=bound(a,level)
                w.writerow([a,level,*row])
                if level==9:print('alpha, beta, lower/central/upper on envelope',a,*row)
    print('Field unit in GeV',H/(2*pi),'shared e-folds',shared)
    curves=[]
    for L in [4,8,16]:
        t,p,edge=evolve(.05,L)
        print('L, physical f, P at exit, median last zero, 90% last zero, outer grid mass',
              L,L*H/(2*pi),np.interp(shared,t,p),np.interp(.5,p,t),np.interp(.9,p,t),edge)
        curves.append(p)
    np.savetxt(base/'persistence.csv',np.column_stack([t]+curves),delimiter=',',header='e_folds,L4,L8,L16',comments='')
if __name__=='__main__':main()
