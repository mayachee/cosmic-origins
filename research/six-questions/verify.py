"""Algebraic tests of the illustrative models in six-questions.html. Units are GeV."""
from math import sqrt, pi
import numpy as np
import sympy as sp
f,v,g,h,k,l=sp.symbols('f v g h k l',positive=True,real=True)
X,A,Z,P,R,U,T=fields=sp.symbols('X A Z P R U T')
q=sp.Matrix([0,0,0,1,-1,-1,1])
W=k*A*(X**2-f**2)+l*Z*(P*R+U*T-v**2/4)+h*X*(U*T-P*R)
assert sp.expand(W-W.xreplace({X:-X,P:U,R:T,U:P,T:R}))==0
assert sp.expand(sum(x*qi*sp.diff(W,x) for x,qi in zip(fields,q)))==0
assert sum(q)==sum(qi**3 for qi in q)==0
H=sp.hessian(W,fields)
print('Gauge invariance and exchange symmetry passed.')
for sign in [1,-1]:
    for b in [1,-1]:
        x=sign*f
        a=b*h*v**2/(8*k*x)
        z=b*h*x/l
        values=[x,a,z]+([v/2,v/2,0,0] if b==1 else [0,0,v/2,v/2])
        vac=dict(zip(fields,values))
        assert all(sp.simplify(sp.diff(W,j).subs(vac))==0 for j in fields)
        assert sp.simplify(sum(qi*val**2 for qi,val in zip(q,values)))==0
        direction=sp.Matrix([qi*val for qi,val in zip(q,values)])
        assert sp.simplify(2*g**2*direction.dot(direction)-g**2*v**2)==0
        HH=H.subs(vac)
        assert HH*direction==sp.zeros(7,1)
        mat=HH.row_join(sp.sqrt(2)*g*direction).col_join((sp.sqrt(2)*g*direction.T).row_join(sp.zeros(1,1)))
        det=sp.factor(mat.det(method="domain-ge"))
        assert det!=0 and len(sp.Poly(det,f,v,g,h,k,l).terms())==1
        print('sign(X), branch, determinant of fermion mass matrix:',sign,b,det)
V=1/.11558491370940188
print('Previous D magnitude without a compensating term (GeV^2):',.11558491370940188*V**2/2)
print('New active field magnitudes (GeV):',V/2)
ratio=.120/.0224
print('Cold dark to baryonic mass ratio:',ratio)
print('Illustrative combined dark mass per net baryon (GeV):',.93827*ratio)
# Stationary clock example. Energies are 0 or 1 in units of hbar*omega.
psi=np.array([0.,1.,1.,0.])/sqrt(2)
total=np.diag([0,1,1,2])
assert np.allclose(total@psi,psi)
for theta in np.linspace(0,2*pi,101):
    clock=np.array([1.,np.exp(-1j*theta)])/sqrt(2)
    s=clock.conj()@psi.reshape(2,2)
    s/=np.linalg.norm(s)
    assert np.isclose(abs(np.sum(s)/sqrt(2))**2,(1+np.cos(theta))/2)
print('Stationary clock example passed at 101 phases.')
