from gravity import *
from pair import state
from field import mode
from scipy.integrate import quad_vec
def moments(r):
    I,J,K=mode(np.sqrt(Kref/r['K']),0).y[4:,-1]
    return np.array([I,J,2*K])
def eig_check(M,g):
    # Larger space with all field/pump occupation numbers, then restrict the interaction
    a=np.diag(np.sqrt(np.arange(1,2*M+1)),1)
    b=np.diag(np.sqrt(np.arange(1,M+1)),1)
    A=np.kron(a,np.eye(M+1));B=np.kron(np.eye(2*M+1),b)
    C=A.T@A+2*B.T@B
    H=A.T@A-g/(2*np.sqrt(M))*(B.T@A@A+B@A.T@A.T)
    assert np.max(abs(H@C-C@H))<1e-10
    ix=np.array([2*j*(M+1)+M-j for j in range(M+1)])
    vals,V=np.linalg.eigh(H[np.ix_(ix,ix)])
    v,_=state(M,g)
    assert abs(abs(v@V[:,0])-1)<1e-12
def conditional(M,g,r):
    v,stats=state(M,g)
    # Half-axis projection directly integrated in momentum space
    def integrand(p):
        h=np.zeros(M+1)
        h[0]=np.pi**(-.25)*np.exp(-p*p/2)
        h[1]=np.sqrt(2)*p*h[0]
        for m in range(1,M):h[m+1]=(np.sqrt(2)*p*h[m]-np.sqrt(m)*h[m-1])/np.sqrt(m+1)
        w=v*((-1j)**np.arange(M+1)*h)[::-1]
        return np.outer(w,w.conj())
    half,err=quad_vec(integrand,0,np.inf,epsabs=1.e-12,epsrel=1.e-12)
    assert abs(np.trace(half)-.5)<1.e-12
    assert np.max(abs(half+half.conj()-np.diag(v*v)))<1.e-12
    # Pad by two for the square of a quadratic observable
    a=np.diag(np.sqrt(np.arange(1,2*M+3)),1)
    Q=a+a.T;P=1j*(a.T-a)
    rho=np.zeros_like(P)
    rho[:2*M+1:2,:2*M+1:2]=2*half
    assert np.linalg.eigvalsh(rho).min()>-1.e-12
    mats=[Q@Q,P@P,(Q@P+P@Q)/2]
    direct=np.array([np.trace(rho@k).real for k in mats])-np.array([1.,1.,0.])
    error=max(abs(direct-delta('positive',M,g)))
    assert error<2e-12
    t=moments(r)
    observable=sum(w*k for w,k in zip(t,mats))-(t[0]+t[1])*np.eye(len(Q))
    mean=np.trace(rho@observable).real
    std=np.sqrt(np.trace(rho@observable@observable).real-mean**2)
    return dict(M=M,g=g,probability=half.trace().real,moment_error=error,mean=mean,std=std,quad_error=err)
def scan(arg):
    i,kind,M,g,noise,method=arg
    r=cat[i-1]
    z=delta(kind,M,g)
    z[2]*=1-2*noise
    return dict(rank=i,kind=kind,M=M,g=g,noise=noise,method=method,integral=weights[i-1]@z,**evolve(r,kind,M,g,noise,method=method,tol=1e-11))
cat=catalogue()
weights=[moments(r) for r in cat]
if __name__=='__main__':
    for m in [1,2,4,6]:eig_check(m,1/3)
    verify=[conditional(m,1/3,cat[0]) for m in [1,2,8,31,32,33]]
    print(verify[4],flush=True);save('direct.csv',verify)
    thresholds=[]
    for i,w in enumerate(weights):
        z=delta('positive')
        crit=(1+(w[:2]@z[:2])/(w[2]*z[2]))/2
        thresholds.append(dict(rank=i+1,I=w[0],J=w[1],K=w[2]/2,error_limit=crit,positive=w@z,negative=w@delta('negative'),ignore=w@delta('ignore')))
    save('thresholds.csv',thresholds)
    print('error limit',thresholds[0],min(r['error_limit'] for r in thresholds),max(r['error_limit'] for r in thresholds),flush=True)
    tasks=[(i,k,32,1/3,0,'RK45') for i in [1,2,9,12,48,118] for k in ['positive','negative','ignore','position','other_position']]
    tasks.extend((1,'positive',32,1/3,e,'DOP853') for e in [0,.05,.1,.15,.19,.2,.201,.202,.205,.21,.25,.3,.4,.5])
    tasks.extend((1,'positive',m,g,0,'DOP853') for m in [1,2,4,8,16,31,32,33,64,128] for g in [.1,.2,1/3,.5,.7,.9])
    with ProcessPoolExecutor(max_workers=5) as pool:
        rows=list(pool.map(scan,tasks))
    save('tests.csv',rows)
    print('solver tests',Counter((r['kind'],r['outcome']) for r in rows[:30]))
    print('readout',[(r['noise'],r['outcome']) for r in rows[30:44]])
    print('parameter scan',Counter((r['g'],r['outcome']) for r in rows[44:]))
    print('disagreements between negative integral and growth',sum((r['integral']<0)!=r['outcome'].isdigit() for r in rows))
    print('max constraint',max(r['max_constraint'] for r in rows))
