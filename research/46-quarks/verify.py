"""Independent weak-basis calculation and tests of an illustrative heavy field."""
from match import *
from domains import kappa,z,top2,nu
from scipy.integrate import solve_ivp
from scipy.special import jv,jvp,gamma,ndtr
import mpmath as mp
mp.mp.dps=60
def det3(D):
    return sum(D[0,j]*(D[1,(j+1)%3]*D[2,(j+2)%3]-D[1,(j+2)%3]*D[2,(j+1)%3]) for j in range(3))
def dettest(row):
    y=list(map(lambda v:mp.mpf(str(v)),row))
    x,t,s,d=y[7:11]
    c1,c2,c3=map(mp.cos,[x,t,s])
    s1,s2,s3=map(mp.sin,[x,t,s])
    U12=mp.matrix([[c1,s1,0],[-s1,c1,0],[0,0,1]])
    U23=mp.matrix([[1,0,0],[0,c2,s2],[0,-s2,c2]])
    U13=mp.matrix([[c3,0,s3*mp.exp(-1j*d)],[0,1,0],[-s3*mp.exp(1j*d),0,c3]])
    V=U23*U13*U12
    assert mp.norm(V.H*V-mp.eye(3))<mp.mpf('1e-50')
    A=mp.diag([t*t for t in y[1:4]])
    B=V*mp.diag([t*t for t in y[4:7]])*V.H
    D=A*B-B*A
    v=mp.im(det3(D))/2
    assert abs(mp.im(sum((D**3)[j,j] for j in range(3)))/6-v)<mp.mpf('1e-53')
    # Rotate both blocks by an unrelated unitary change of basis.
    W=U12*U13*U23
    Ae,Be=W.H*A*W,W.H*B*W
    assert abs(mp.im(det3(Ae*Be-Be*Ae))/2-v)<mp.mpf('1e-53')
    return float(v)
for row in rows:
    a=dettest(row)
    print('mu, determinant/2 imaginary part, product, relative mismatch',row[0],a,invariant(row),a/invariant(row)-1)
    assert abs(a/invariant(row)-1)<1e-12 and abs(Jangle(row)/row[-1]-1)<.01
    r=row.copy()
    r[10]*=-1
    assert abs(dettest(r)/a+1)<1.e-12
    for j in [1,2,4,5]:
        r=row.copy()
        r[j]=r[j+1]
        assert abs(dettest(r))<1e-52
print('Unitarity, basis rotation, CP reversal, mass degeneracy checks passed')
# V = M^2 B^2/2 - M^3 B (p sin theta + q I). Integrate out B at tree level.
# Vextra/F^2 = -(M^4/(2F^2)) (p sin theta + q I)^2
# hence extra magnitude of negative curvature is p^2 M^4/F^2.
pcrit=sqrt(top2)*F/M**2
print('Reference hill curvature, pcrit, p to reach old 95% for q=1',top2,pcrit,threshold/flat)
print('Ratio of extra curvature to original for naive p at q=1',(threshold/flat/pcrit)**2)
# Recompute point statistics when the even-in-theta term changes the instability.
def shifted(p,q=1):
    newtop=top2+(p*M*M/F)**2
    v=sqrt(2.25+newtop/H**2)
    al=v-1.5
    k=np.geomspace(1,256,8193)
    w=np.hypot(k,1.)
    G=2**(v-1)*gamma(v)*(k*np.sqrt(k/w))/k**v*((.5-1j*w)*jv(v,k)+k*jvp(v,k))
    sig=H/(2*pi)*np.sqrt(np.trapezoid(abs(G)**2,x=np.log(k)))
    dx=p*q*flat*12*F/(2*v*al)
    return sig,dx/sig,ndtr(dx/sig)
for frac in [0,.01,.1,1.]:
    p=pcrit*sqrt(frac)
    sd,shift,prob=shifted(p)
    print('Fraction of original curvature, p, xi equiv, updated sigma, shift, positive-point probability, q for old xi95',frac,p,p*flat,sd,shift,prob,threshold/(p*flat) if p else 'none')
    if frac==0:assert abs(sd/sigma-1)<1e-12
grid=np.linspace(0,pcrit,151)
P=[shifted(p)[2] for p in grid]
print('Max tested positive point probability with q=1 on 151-point grid up to equal curvature',max(P))
print('Small-shift signed yield (old fit and unit curvature factor)',8.698176765131204e-11*erf(I/unit/sqrt(2)))
# Step 45 files are fixed draws. Confirm their recorded samples.
assert signs('base',0)==(3083,3072,2037)
assert signs('base',1e-17)==(7971,37,184)
assert signs('base',-1e-17)==(40,7992,160)
print('Reference simulations reproduced. PASS')
