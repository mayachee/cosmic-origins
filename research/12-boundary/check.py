from smooth import *
import sympy as sy
def verify_algebra():
    d=sy.Matrix([1,2,2,2,2])
    G=sy.diag(*list(d))-d*d.T
    Gi=sy.diag(*[1/u for u in d])-sy.ones(5)/8
    assert Gi*G==sy.eye(5) and (d.T*Gi*d)[0]==-sy.Rational(9,8)
    H,P,W,S,X,D,rho,lam0=sy.symbols('H P W S X D rho lambda')
    theta=H+2*P
    # S = sum of squared sphere rates, W = sum of flux energies
    residual=2*H*P+2*P**2-S+X-lam0-W-rho
    Pdot=lam0+W-X+rho+D/2-theta*P
    Hdot=(lam0-W)/4+rho/4-7*D/8-theta*H
    assert sy.simplify(Pdot-H*P+S-D/2+residual)==0
    assert sy.simplify(Hdot+2*Pdot-(9*lam0/4+7*W/4-2*X-theta**2+9*rho/4+D/8))==0
    print('Kinetic inverse, volume signature, focusing and constraint identities passed.',flush=True)
def numerical():
    peak=0;maxdiff=0;maxeq=0
    rows=list(csv.DictReader((root/'smooth-test.csv').open()))
    for r in rows:
        C=float(r['C']);power=int(r['power'])
        b,sol,u=evolution(C,power,cut=1e-6,tol=2e-10,method='RK45')
        assert u['outcome']==r['outcome']
        maxdiff=max(maxdiff,abs(u['time_end']-float(r['time_end'])))
        maxeq=max(maxeq,abs(u['circle_at_turn']-float(r['circle_at_turn'])))
        peak=max(peak,u['time_error'],u['cap_error'])
    print('All 18 cap integrations agree. Max cutoff change in matched circle',maxeq,'time difference',maxdiff,'constraint residual',peak,flush=True)
    assert maxdiff<.001 and maxeq<1e-6 and peak<1e-7
    data=np.genfromtxt(root/'ensemble.csv',delimiter=',',names=True)
    count=0;worst=0
    for eps in [.001,.01,.1]:
        b=data[data['eps']==eps]
        # Include every exceptional positive-P contraction, both polarities
        # nearest the separation and a fixed subsample.
        ix=np.unique(np.r_[np.where((b['sum_p']>0)&(b['outcome']==-1))[0],np.argsort(abs(b['sum_p']))[:8],np.arange(0,len(b),200)])
        for i in ix:
            r=b[i];p=np.array([r[f'p{j+1}'] for j in range(4)])
            sol,s=run(eps,p)
            assert s['outcome']==('contracts' if r['outcome']==-1 else 'three')
            worst=max(worst,abs(s['stop_time']-r['stop_time']))
            count+=1
    print(count,'adaptive ensemble checks agreed. Largest time difference',worst)
if __name__=='__main__':verify_algebra();numerical()
