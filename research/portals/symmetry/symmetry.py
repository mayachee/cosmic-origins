"""Symmetry breaking, leading logarithms and scalar sensitivity. GeV throughout."""
from pathlib import Path
import csv
import math as m
import numpy as np
import sympy as sp
from radiative import M,G,K,C,TARGET,fit,estimate,matrix_check

OUT=Path(__file__).resolve().parent
V=1/G
LAMBDA_S=.5
F=200000.
def check_vacua():
    # The first and second indices in each pair are exchanged by the symmetry.
    p,n,u,w,r,s=fields=sp.symbols('p n u w r s', real=True)
    f,v,a,b,c,d=sp.symbols('f v a b c d',positive=True)
    potential=(a*(p*p+n*n-f*f)**2/4+b*p*p*n*n/2+
               c*(u*u+w*w+r*r+s*s-v*v)**2/4+
               d*(p*p*(r*r+s*s)+n*n*(u*u+w*w))/2)
    assert sp.expand(potential-potential.xreplace(dict(zip(fields,[n,p,r,s,u,w]))))==0
    hessian=sp.hessian(potential,fields)
    for sign in (-1,1):
        for branch in (1,-1):
            vals=[sign*f,0,v,0,0,0] if branch==1 else [0,sign*f,0,0,v,0]
            vacuum=dict(zip(fields,vals))
            assert potential.subs(vacuum)==0
            assert all(sp.diff(potential,x).subs(vacuum)==0 for x in fields)
            spectrum=[2*a*f*f,b*f*f+d*v*v,2*c*v*v,0,d*f*f,d*f*f]
            if branch==-1:
                spectrum=[spectrum[i] for i in (1,0,4,5,2,3)]
            assert sp.simplify(hessian.subs(vacuum)-sp.diag(*spectrum))==sp.zeros(6)
    # The effective potential is expanded in z = |S_light|^2 at z=0, X_active=f.
    z=sp.Symbol('z',real=True)
    heavy_x=sp.expand(hessian[1,1].subs({p:f,n:0,u:sp.sqrt(2*z),w:0,r:0,s:0}))
    heavy_s=sp.expand(hessian[4,4].subs({p:f,n:0,u:sp.sqrt(2*z),w:0,r:0,s:0}))
    assert sp.expand(heavy_x-b*f*f-2*d*z)==0
    assert sp.expand(heavy_s-d*f*f-c*(2*z-v*v))==0
    H,q,j=sp.symbols('H q j',positive=True)
    term=(H+j*z)**2*(sp.log((H+j*z)/q**2)-sp.Rational(3,2))/(64*sp.pi**2)
    assert sp.simplify(sp.diff(term,z).subs(z,0)-H*j*(sp.log(H/q**2)-1)/(32*sp.pi**2))==0

def heavy(f,ls=LAMBDA_S):
    # rho = kappa = 1, MS-bar scale f, one real X and two real components of S.
    Hx=f*f
    Hs=f*f-ls*V**2
    assert Hs>0
    dx=-Hx/K
    ds=2*ls*Hs*(m.log(Hs/(f*f))-1)/K
    return dx,ds,abs(dx+ds)/(ls*V**2)

def main():
    check_vacua()
    print('Exchange invariance, four minima, Hessians and scalar derivative verified.')
    rows=[]
    for f in (2e4,6e4,2e5,6e5,2e6):
        ratio=f/M
        for y in (0.,.2,.4,fit(ratio)):
            d,a,b,eps=estimate(y,ratio)
            np.testing.assert_allclose(matrix_check(y,ratio),[d,a,b,eps],atol=1e-16)
            np.testing.assert_allclose(matrix_check(y,ratio,True),0,atol=1e-16)
            # Above f both branches contribute. Reversing dark charges flips the mixed trace.
            for sign in [1,-1]:
                rows.append([f/1000,y,sign,sign*d,sign*eps,*heavy(f)])
            assert rows[-1][4]==-rows[-2][4]
        assert m.isclose(eps,TARGET,rel_tol=1e-13)
    with (OUT/'branches.csv').open('w',newline='') as h:
        csv.writer(h).writerows([['f_TeV','y','light_branch','signed_running_gap_GeV','signed_epsilon_LL',
            'delta_X_GeV2','delta_S_GeV2','abs_heavy_over_tree'],*rows])
    print('Rows in branches.csv:',len(rows))
    print('Benchmark f, v, tree |coefficient|:',F,V,LAMBDA_S*V**2)
    print('Heavy contributions in GeV^2 and ratio:',heavy(F))
    print('For y=.4, gap, mass term, direct term, net:',estimate(.4,F/M))
    print('Fitted y, gap, mass term, direct term, net:',fit(F/M),*estimate(fit(F/M),F/M))
    print('Scale where S term alone matches tree at leading order in v/f, GeV:',m.sqrt(K/2)*V)
if __name__=='__main__':
    main()
