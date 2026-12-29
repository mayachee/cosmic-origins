"""Step 49. Natural units. Uses the Step 33 background and Step 43 toy decay convention."""
from pathlib import Path
import csv
import numpy as np
from math import pi,cos,sqrt,sin,radians,exp
import mpmath as mp
from scipy.integrate import quad
from scipy.optimize import brentq,root
import reheating as bg

mp.mp.dps=55
out=Path(__file__).parent
D=1.e14
M=1.e12
t=1.e13
v=174.
m=sqrt(2)*3.9612634383510366
th=radians(24.638107855070277)
z0=cos(pi/4)
target=bg.YB
c=bg.c
T0=1.e6
X0=589870.6259145341
F0=4.783215913943054e16
g0=.4
def eval_model(g,X,theta):
    Y=g*(D**2-t**2)/D/sqrt(1-g**2*(1+(t/D)**2))
    M2=t*(1+Y**2/(D**2-t**2))
    w=mp.mpf(X)*mp.exp(1j*theta)
    B=mp.matrix([[M,0,w,0],[0,M2,Y,0],[w,Y,0,D],[0,0,D,0]])/D
    e,U=mp.eighe(B.H*B)
    Z=U.T*B*U
    for j in range(4):
        phase=mp.exp(-.5j*mp.arg(Z[j,j]))
        for i in range(4): U[i,j]*=phase
    assert mp.norm(U.T*B*U-mp.diag([mp.sqrt(q) for q in e]))<1e-38
    h=[U[3,j] for j in range(4)]
    inv=sum(h[j]**2/(D*mp.sqrt(e[j])) for j in range(4))
    analytic=(w**2/M+mp.mpf(Y)**2/M2)/mp.mpf(D)**2
    assert abs(inv/analytic-1)<1e-40 and abs(inv/(B**-1)[3,3]*D-1)<1e-40
    m1=D*mp.sqrt(e[0])
    eps=3*m1/(32*mp.pi)*mp.im(inv*mp.conj(h[0])**2/abs(h[0])**2)
    width=abs(h[0])**2*m1/(8*mp.pi)
    mass=abs(inv)*v*v*1e9
    # Reconstruct the F that makes this angle stationary at one loop.
    roots=[float(q) for q in e]
    L=2*(M/D)*(M2/D)*(X/D)**2*(Y/D)**2
    def A(angle):
        def integrand(s):
            p=(s+roots[0])*(s+roots[1])*(s+roots[2])*(s+roots[3])
            return s*s/(p+L*s*(cos(2*angle)-cos(2*theta)))
        return D**4*L/(16*pi*pi)*quad(integrand,0,np.inf,epsabs=1e-12,epsrel=1e-12)[0]
    F=sqrt(2*cos(theta)*A(theta)/(m*m*(cos(theta)-z0)))
    crit=sqrt(2*A(0)/(m*m*(1-z0)))
    assert F>crit
    return np.array([float(i) for i in (eps,width,mass,F,crit,m1,Y,M2)])
def background(T):
    a=bg.evolve(T,N=46.55831900718434)
    return a[1],a[5]
def ceiling(mass,T,eff=1):
    # mass in eV
    return c*background(T)[1]*3*M/(32*pi)*mass*1e-9/v**2*eff
def refit(scale,angle):
    def residual(q,detail=False):
        g,X,T=np.exp(q)
        eps,width,mass,F,crit,m1,Y,M2=eval_model(g,X,angle)
        dec,yn=background(T)
        yb=-c*eps*yn
        if detail:
            return [angle*180/pi,g,X,T,F,crit,mass,eps,width,yn,yb,yb/target,Y,M2]
        return np.log([mass/scale,width/dec,yb/target])
    sol=root(residual,np.log([.13,6e6,1.e7]),tol=1e-10)
    assert sol.success and np.max(abs(residual(sol.x)))<1e-8
    return residual(sol.x,True)
if __name__=='__main__':
    eps,w,nu,F,crit,m1,Y,M2=eval_model(g0,X0,th)
    neg=eval_model(g0,X0,-th)
    assert abs(neg[0]/eps+1)<1e-12 and np.allclose(neg[1:],[w,nu,F,crit,m1,Y,M2],atol=0,rtol=1e-12)
    dec,yn=background(T0)
    need=target/(c*yn)
    minimum=target/ceiling(1,T0)
    print('Step 33 target Y_B, Y_N, required |epsilon|',target,yn,need)
    print('Step 43 epsilon, width, reconstructed F, mass eV, phase efficiency',eps,w,F,nu,minimum/nu)
    print('Step 43 |Y_B|, matched mass density dark particle GeV (conditional)',abs(c*yn*eps),c*bg.m0)
    assert abs(w/dec-1)<1e-8 and abs(F/F0-1)<1e-9 and abs(eps/need+1)<1e-8
    print('Minimum effective mass eV',minimum)
    print('Parent mass cancellation check')
    for parent in [1e11,1e12,1e13]:
        ymax=c*(yn*M/parent)*3*parent/(32*pi)*.12e-9/v**2
        assert abs(ymax/ceiling(.12,T0)-1)<1e-12
        print(parent,ymax)
    atm=sqrt(2.513e-3)
    for cap in [.12,atm]:
        print('Cap eV, max Y_B, fraction, necessary T_R GeV at efficiencies 1 and 0.5',cap,ceiling(cap,T0),ceiling(cap,T0)/target,*[brentq(lambda T:ceiling(cap,T,eff)-target,1e6,5e7) for eff in [1,.5]])
    minima,maxima=np.loadtxt(out/'base.csv',delimiter=',',skiprows=1,usecols=(0,1)).T
    pos=(minima>0).sum()
    neg=(maxima<0).sum()
    n=len(minima)
    assert (n,pos,neg)==(8192,2981,2936)
    print('Original grids, +, -, mixed',n,pos,neg,n-pos-neg)
    print('Paired grids, +, -, mixed',2*n,pos+neg,pos+neg,2*(n-pos-neg))
    print('Per-sign symmetrized share', (pos+neg)/(2*n))
    with (out/'refits.csv').open('w',newline='') as file:
        writer=csv.writer(file)
        writer.writerow('angle_deg,g,X_GeV,TR_GeV,F_GeV,Fcrit_GeV,mnu_eV,epsilon,width_GeV,YN,YB,YB_over_target,Y_GeV,M2_GeV'.split(','))
        for angle in [th,radians(15),radians(35)]:
            row=refit(atm,angle)
            print('Conditional refit',*row)
            writer.writerow(row)
    print('PASS')
