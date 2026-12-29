"""Leading logarithms in a hypothetical vectorlike portal. All masses in GeV."""
import csv
from pathlib import Path
from math import sqrt, pi, log, isclose
import numpy as np

OUT=Path(__file__).resolve().parent
M=2000.
G=.11558491370940188
E=sqrt(4*pi/137.036)
K=16*pi*pi
C=E*G/(6*pi*pi)
TARGET=3.6e-6

def estimate(y,ratio):
    """ratio is the high boundary scale divided by M. Positive gap means F+ lighter."""
    t=y*y*log(ratio)/K
    gap=3*M*t
    mass=C*gap/M
    direct=-1.5*C*t
    return gap,mass,direct,mass+direct

def fit(ratio):
    return sqrt(TARGET*K/(1.5*C*log(ratio)))

def matrix_check(y,ratio,mirror=False):
    # Weyl basis (F+, F+^c, F-, F-^c, E0, E0^c)
    Y=np.diag([-1.,1.,-1.,1.,-1.,1.])
    D=np.diag([1.,-1.,-1.,1.,0.,0.])
    assert np.trace(Y@D)==np.trace(Y@D@D@D)==np.trace(Y@Y@Y@D)==0
    m=np.kron(np.eye(3),np.array([[0,M],[M,0]]))
    # S F+^c E0, S* F+ E0^c. The mirror couples F- to E0 with S and S* exchanged.
    B=np.zeros_like(m)
    B[1,4]=B[4,1]=y
    Bt=np.zeros_like(m)
    Bt[0,5]=Bt[5,0]=y
    if mirror:
        B[2,5]=B[5,2]=y
        Bt[3,4]=Bt[4,3]=y
    assert np.allclose(D@B+B@D,-B) and np.allclose(D@Bt+Bt@D,Bt)
    for b in [B,Bt]:
        assert np.allclose(Y@b+b@Y,0)
    real_fields=[(B+Bt)/sqrt(2),1j*(B-Bt)/sqrt(2)]
    wf=sum(a.conj().T@a for a in real_fields)
    beta=(wf.conj()@m+m@wf)/2+2*sum(a@m.T@a for a in real_fields)
    tr=sum(np.trace(a@a.conj().T@Y@D) for a in real_fields).real
    # Sign chosen for the quoted epsilon = -xi, after projection to the photon.
    L=log(ratio)
    gap=(beta[0,1]-beta[2,3]).real*L/K
    mass=(8/3)*E*G/K*gap/M
    direct=2*E*G*tr*L/K**2
    return np.array([gap,mass,direct,mass+direct])

def main():
    data=[]
    for r in [10.,30.,100.,300.,1000.,3000.,10000.]:
        for y in [0.,.1,.2,.3,.4,.5,.6,fit(r)]:
            v=estimate(y,r)
            np.testing.assert_allclose(matrix_check(y,r),v,rtol=1e-12,atol=1e-19)
            np.testing.assert_allclose(matrix_check(y,r,True),0,atol=1e-16)
            data.append([r*M/1000,y,*v,fit(r)])
        assert isclose(estimate(fit(r),r)[-1],TARGET,rel_tol=1e-13)
    with (OUT/'scan.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['boundary_TeV','y','running_gap_GeV','eps_from_gap','eps_direct','eps_total_LL','y_for_target'])
        w.writerows(data)
    gap,first,second,net=estimate(.4,100)
    assert isclose(estimate(.4,1)[3],0)
    print('56 matrix checks, 56 symmetric controls and 7 inverse fits passed.')
    print('Boundary 200 TeV, y=0.4')
    print('Running gap in GeV, mass term, direct term, sum:',gap,first,second,net)
    print('Fit at 200 TeV:',fit(100),estimate(fit(100),100))
    print('Earlier one-loop gap for fixed lighter mass:',M*np.expm1(TARGET/C))
    print('Neglected finite-vev one-loop term at fitted y and degenerate diagonal masses:',-C/2*np.log1p(-fit(100)**2/(2*G**2*M**2)))
    print('Equivalent bias from a 1 GeV input gap:',C/M)
if __name__=='__main__':
    main()
