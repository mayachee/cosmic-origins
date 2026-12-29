from model import *
from field import mode,signal
from concurrent.futures import ProcessPoolExecutor
def coefficient(b):
    def rhs(t,y):
        f,p,q=y
        return p,b*f-np.tanh(t)*p,p*p/np.cosh(t)
    sol=solve_ivp(rhs,[0,27],[1,0,0],method='DOP853',rtol=1e-11,atol=1e-13)
    assert sol.success
    return sol.y[-1,-1]
S=signal(mode(1,0),0,.2,np.pi/2,36)[1]
eig,V=spectrum(3)
W=np.array([coefficient(b) for b in eig])
def predict(v,eta):return np.sqrt(-eta*S/(2*(W@((V.T@v)**2))))
def task(args):
    d,n,v,eta,eps=args
    r=run(d,v,eps,eta)
    return dict(test=n,**r)
if __name__=='__main__':
    print('S, beta, W',S,eig,W,flush=True)
    spec=[];jobs=[]
    for d in flux:
        eigd,Q=spectrum(d)
        for j,b in enumerate(eigd):
            spec.append(dict(d=d,mode=j+1,beta=b,exponent=(-1+np.sqrt(complex(1+4*b)).real)/2,**{f'v{i+1}':x for i,x in enumerate(Q[:,j])}))
    save('spectrum.csv',spec)
    for j in range(3):
        for side in [-1,1]:
            v=side*V[:,j]
            for eta in [1e-4,1e-6]:
                e=predict(v,eta)
                for fac in [.95,1.05]:
                    jobs.append((3,f'axis {j+1} factor {fac}',v,eta,e*fac))
    for i,v in enumerate(directions()):
        for fac in [.95,1.05]:
            jobs.append((3,f'grid {i} factor {fac}',v,1e-4,predict(v,1e-4)*fac))
    with ProcessPoolExecutor(max_workers=5) as pool:
        rows=list(pool.map(task,jobs))
    for r,(_,_,v,eta,e) in zip(rows,jobs):
        r['prediction']=predict(v,eta)
        r['expected']='target' if e<r['prediction'] else 'contract'
        print(r['test'],eta,e,r['outcome'],r['expected']==r['outcome'],flush=True)
    save('boundary.csv',rows)
    print('Matches',sum(r['expected']==r['outcome'] for r in rows),'of',len(rows))
