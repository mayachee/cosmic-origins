"""Step 47. Static matching, mixed scalar one-loop estimate and stress tests."""
import mpmath as mp
from match import F,M,I,H,R,flat,unit,alpha,sigma,fields,signs
from domains import z,top2,kappa,th,Ne,exitN
from math import sqrt,cos,sin,pi,exp
import reheating as bg
p=q=.01
amp=p*q*I*M**4
eta=(p*M/F)**2
force=amp/F**2
shift=p*q*flat/unit
bar=F**2*kappa*(1-z)**2
mp.mp.dps=88
mP=mp.mpf(M)
fP=mp.mpf(F)
eP=(mp.mpf(p)*mP/fP)**2
def curvature(t):
    return 2*mp.mpf(kappa)*(mp.mpf(z)*mp.cos(t)-mp.cos(2*t))+mp.mpf(force)*mp.sin(t)
def eigen(t):
    # Mass matrix on the heavy-field valley in canonical scalar coordinates.
    r=curvature(t)/mP**2
    T=1+eP+r
    heavy=(T+mp.sqrt(T*T-4*r))/2
    return heavy*mP**2,r/heavy*mP**2
def cw(x,mu):
    return x**2*(mp.log(x/mu**2)-mp.mpf('1.5'))/(64*mp.pi**2)
def mix(t,mu):
    return cw(eigen(t)[0],mu)-cw(mP**2*(1+eP),mu)
def check():
    print('X = p q I M^4, force, eta, shift per sigma',amp,force,eta,shift)
    print('All positive, negative, mixed at +/- q',signs('base',p*q*flat),signs('base',-p*q*flat))
    print('Max angular energy excursion due to tilt / barrier',2*amp/bar)
    print('Fractional splitting tolerance near zero',top2*F**2/(p*p*M**4))
    print('Heavy pair constant vacuum magnitude / background',p*p*M**4/(2*bg.rhoi))
    print('Zero-start maximum fractional displacement using total energy',sqrt(2*bg.rhoi)/(p*M**2))
    for val in [0,.12,th,1.1]:
        a=mp.mpf(val)
        u=mp.matrix([mp.sin(a),mp.cos(a)])
        v=mp.matrix([mp.cos(a),-mp.sin(a)])
        # Explicit Cartesian Hessian using the heavy minimum.
        B=mp.matrix([p*mP*u[0]+mp.mpf(force)*fP**2/(mp.mpf(p)*mP**3),p*mP*u[1]])
        mix0=-mp.mpf(p)*mP**3/fP
        h=curvature(a)-mp.mpf(force)*mp.sin(a)+mp.mpf(p)*mP**3*(B.T*u)[0]/fP**2
        H3=mp.matrix([[h,mix0*v[0],mix0*v[1]],[mix0*v[0],mP**2,0],[mix0*v[1],0,mP**2]])
        checkev=mp.eigsy(H3,eigvals_only=True)
        heavy,light=eigen(a)
        assert abs(light-checkev[0])<mp.mpf('1e-48')
        assert abs(heavy-checkev[2])<mp.mpf('1e-48')
        assert abs(checkev[1]-mP**2)<mp.mpf('1e-48')
        assert abs(h-(H3[0,1]**2+H3[0,2]**2)/mP**2-curvature(a))<mp.mpf('1e-50')
    for mu in [mP/2,mP,2*mP]:
        # CW heavy eigenvalue, subtract only its theta-independent value.
        V=lambda a:mix(a,mu)
        slope=mp.diff(V,0)/fP**2
        second=mp.diff(V,0,2)/fP**2
        approx=eP*mP**2/(32*mp.pi**2*fP**2)*(mp.log((1+eP)*mP**2/mu**2)-1)
        assert abs(slope/force/approx-1)<mp.mpf('1e-14')
        print('mu/M, signed heavy correction to slope / |tree slope|, signed correction / |hill curvature|',float(mu/mP),float(slope/force),float(second/top2))
    print('PASS: Cartesian Hessian, static elimination, heavy slope expansion.')
if __name__=='__main__':check()
