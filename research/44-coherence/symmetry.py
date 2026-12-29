"""A periodic, two-mixing variant of the Step 42 model. Energies in GeV."""
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
import mpmath as mp
from math import pi,sqrt,cos,sin,log
mp.mp.dps=65
out=Path(__file__).resolve().parent
D=1.e14
M1=1.e12
t=1.e13
g=.4
Y=g*(D**2-t**2)/D/sqrt(1-g**2*(1+(t/D)**2))
M2=t*(1+Y**2/(D**2-t**2))
a=5.970243885016593e-9
required=3.4840050972056736e-4
m=sqrt(2)*3.9612634383510366
F0=1.e12
star=pi/4
z0=cos(star)
def matrix(theta,X):
    e=mp.exp(1j*theta)
    return mp.matrix([[M1,0,X*e,0],[0,M2,Y,0],[X*e,Y,0,D],[0,0,D,0]])/D
def source(theta,X,detail=False):
    B=matrix(theta,X)
    eig,U=mp.eighe(B.H*B)
    # Takagi phases make diagonal entries real positive.
    Z=U.T*B*U
    for j in range(4):
        phase=mp.exp(-.5j*mp.arg(Z[j,j]))
        for i in range(4):U[i,j]*=phase
    masses=[mp.sqrt(r)*D for r in eig]
    assert mp.norm(U.T*B*U-mp.diag(masses)/D)<mp.mpf('1e-42')
    h=[U[3,j] for j in range(4)]
    invsum=sum(h[j]**2/masses[j] for j in range(4))
    assert abs(invsum-(B**-1)[3,3]/D)<mp.mpf('1e-60')
    eps=3/(32*mp.pi)*masses[0]*mp.im(invsum*mp.conj(h[0])**2/abs(h[0])**2)
    if detail:
        return [float(i) for i in masses],[float(abs(i)) for i in h],float(eps)
    return float(-eps/required),float(abs(h[0])/a)
X=brentq(lambda x:source(star,x)[1]-1,1e4,2e6)
B=matrix(0,X)
roots=[float(i) for i in mp.eighe(B.H*B,eigvals_only=True)]
L=2*(M1/D)*(M2/D)*(X/D)**2*(Y/D)**2
def poly(s):
    return (s+roots[0])*(s+roots[1])*(s+roots[2])*(s+roots[3])
def loop(c=1):
    # dV/dcos(2theta) = -loop, s = Euclidean momentum squared / D^2
    return D**4*L/(16*pi*pi)*quad(lambda s:s*s/(poly(s)+L*s*(c-1)),0,np.inf,
                                  epsabs=1e-13,epsrel=1e-12)[0]
A=loop()
Fcrit=sqrt(2*A/(m*m*(1-z0)))
def minimum(F):
    # Positive-cosine half is favored over its reflection by the tree term.
    def derivative(z):
        return 2*m*m*F*F*(z-z0)-4*z*loop(2*z*z-1)
    return 0. if F<=Fcrit else np.arccos(brentq(derivative,z0,1.))
if __name__=='__main__':
    print('M1, M2 bare, D, X, Y',M1,M2,D,X,Y)
    print('Tree angle physical masses, coupling magnitudes, signed epsilon',source(star,X,True))
    print('Tree angle and aligned fraction of target, relative coupling',source(star,X),source(0,X))
    print('A at c=1 and c=-1 (GeV^4)',A,loop(-1))
    print('Physical mass requested, loop curvature scale at zero, squared ratio',m,2*sqrt(A)/F0,4*A/(m*F0)**2)
    print('Tree local quartic V4/6, magnitude of leading loop quartic at zero',-m*m/(6*F0**2),16*A/(6*F0**4))
    print('Largest fraction of loop compatible with displaced minimum at F0',(F0/Fcrit)**2)
    print('Critical F at fixed X, Y and angular mass',Fcrit)
    def ratio(f):
        return source(minimum(f),X)[0]
    fit=brentq(lambda f:ratio(f)-1,Fcrit,10*Fcrit)
    assert abs(ratio(fit)-1)<1e-10
    print('F at formal fixed-yield crossing, angle (deg), relative h',fit,np.degrees(minimum(fit)),source(minimum(fit),X)[1])
    for f in [F0,Fcrit,fit,1e17,1e18]:
        print('F, angle in degrees, source ratio, width ratio',f,np.degrees(minimum(f)),ratio(f),source(minimum(f),X)[1]**2)
    table=[]
    for f in np.unique(np.r_[np.geomspace(F0,1e18,101),np.linspace(Fcrit,Fcrit*1.8,60),Fcrit,fit]):
        th=minimum(f)
        r,h=source(th,X)
        table.append([f,np.degrees(th),r,h*h,2*sqrt(A)/f])
    np.savetxt(out/'scan.csv',table,delimiter=',',comments='',header='F_GeV,angle_deg,source_over_required,two_body_width_ratio_approx,loop_mass_GeV')
