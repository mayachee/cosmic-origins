from field import cap_slope,cov,quad,parameters
from field import save,root
from pair import delta
import csv
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
from scipy.integrate import solve_ivp
import numpy as np
Kref=parameters()[2]
def evolve(item,kind="positive",M=32,coupling=1/3,noise=0.,eta=1e-4,method='DOP853',tol=2e-11,lam=.775,finish=700):
    a=(np.fromstring(item['flux'],sep=' ')/3)**2
    K=item['K'];mu=np.sqrt(Kref/K);D=cap_slope(mu,0)
    xx=np.array([item['x'+str(i)] for i in range(1,5)])
    k=np.sqrt(K)
    g=delta(kind,M,coupling)
    g[2]*=1-2*noise
    def stress(f,b,q,c):
        V=eta*K*quad(b,c,g)
        W=eta*Kref*quad(f,q,g)
        return (V+W)/2,(V-W)/2
    q0=[1/np.sqrt(2*D),0.,0.,np.sqrt(D/2)]
    rho,p=stress(*q0)
    # Apply a common scale to x. Solve W*u^2 - X*u + lambda + rho=0 near u=1.
    X=sum(xx); W=a@(xx*xx)
    disc=X*X-4*W*(lam+rho)
    if disc<=0:raise ValueError('no nearby constrained start')
    u=2*(lam+rho)/(X+np.sqrt(disc))
    y0=np.r_[-.5*np.log(u*xx),-np.log(k),np.zeros(5),q0,0.,0.]
    def rhs(t,y):
        h=y[5:9];H=y[9]
        f,b,q,c=y[10:14]
        rho,p=stress(f,b,q,c)
        X=np.exp(-2*y[:4]);theta=H+2*sum(h)
        L=(lam-a@(X*X)+(rho-p)/2)/4
        out=np.empty(16)
        out[:5]=y[5:10];out[5:9]=L+2*a*X*X-X-theta*h;out[9]=L-theta*H
        out[10:14]=k*b,-theta*b-k*mu*mu*f,k*c,-theta*c-k*mu*mu*q
        out[14:]=np.exp(-y[4])*np.array([(rho+p)/2,h@h])
        return out
    def stop(t,y):return y[9]+2*sum(y[5:9])+2
    stop.terminal=True;stop.direction=-1
    z=solve_ivp(rhs,[0,finish],y0,method=method,rtol=tol,atol=tol*.01,events=stop)
    assert z.success
    y=z.y;X=np.exp(-2*y[:4]);h=y[5:9];H=y[9];P=h.sum(0);theta=H+2*P
    rho,p=stress(*y[10:14])
    err=(theta**2-H**2-2*(h*h).sum(0))/2+(X-a[:,None]*X**2).sum(0)-lam-rho
    drift=P*np.exp(-y[4])+y[14]+y[15]

    # Check the fixed-point equations with the measured final H, h, x.
    last=X[:,-1];hfin=h[:,-1];rate=H[-1];small=last>1e-5
    d=9-2*sum(small)
    L=(lam-a@(last*last))/4
    res=max(abs(np.r_[L-d*rate**2,L+2*a[small]*last[small]**2-last[small],last[~small],hfin-np.where(small,0,rate),rho[-1],p[-1]]))
    outcome='contract' if z.status else str(d) if rate>1e-5 and res<1e-6 else 'open'
    return dict(outcome=outcome,max_constraint=max(abs(err)),max_balance=max(abs(drift)),end=z.t[-1],H=rate,
                compact=''.join(str(i+1) for i in range(4) if small[i]) if outcome.isdigit() else '',residual=res)
def catalogue():
    with open(root/'catalogue.csv') as f:records=list(csv.DictReader(f))
    for i,r in enumerate(records):
        r['rank']=i+1
        for k in ['K','x1','x2','x3','x4','volume']:r[k]=float(r[k])
    return records
def job(t):
    r,k=t
    return dict(rank=r['rank'],flux=r['flux'],branch=r['branch'],kind=k,**evolve(r,k))
if __name__=='__main__':
    cat=catalogue()
    tasks=[(r,k) for k in ['positive','negative','ignore'] for r in cat]
    with ProcessPoolExecutor(max_workers=5) as pool:
        rows=[]
        for row in pool.map(job,tasks):
            rows.append(row)
            if len(rows)%len(cat)==0:print(row['kind'],Counter(r['outcome'] for r in rows[-len(cat):]),rows[-len(cat)],flush=True)
    save('gravity.csv',rows)
    print('max errors',max(r['max_constraint'] for r in rows),max(r['max_balance'] for r in rows))
