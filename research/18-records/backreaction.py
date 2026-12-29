"""Recompute the Step 17 mean source after a closed pointer interaction."""
from records import ground,state
from gravity import catalogue,evolve,Kref,save
from field import mode
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
N=65535; x,p,_=ground(N,.5)
b=x@p
v,d=state(32,1/3);var=1+2*d['n'];off=2*d['c']
def cov(s,t):
    u=var*np.exp(2*(t/(.01*N))**2)-1
    return np.array([u,u,s*off*b])
def trial(arg):
    item,s,t,method=arg
    g=cov(s,t)
    r=evolve(item,g,method=method, tol=1e-11)
    return dict(rank=item['rank'],flux=item['flux'],majority=s,tau=t,method=method,diag_excess=g[0],cross=g[2],**r)
if __name__=='__main__':
    cat=catalogue()
    I,J,C=mode(np.sqrt(Kref/cat[0]['K']),0).y[-3:,-1]
    threshold=.01*N*np.sqrt(.5*np.log((1-2*C*off*b/(I+J))/var))
    print('Estimated crossover',threshold,flush=True)
    tasks=[(r,s,1,'DOP853') for s in [1,0,-1] for r in cat]
    tasks.extend((cat[0],s,t,method) for t in [0,.1,.25,.5,1,2,4,8,16,32,64,72,73,74,75,76,80,100] for s in [1,0,-1] for method in ['DOP853','RK45'])
    with ProcessPoolExecutor(max_workers=5) as pool:rows=list(pool.map(trial,tasks))
    save('response.csv',rows)
    print(Counter((r['majority'],r['outcome']) for r in rows[:354]))
    print('Rank1',[(r['tau'],r['outcome']) for r in rows[354::6]])
    for u,v in zip(rows[354::2],rows[355::2]):
        assert u['outcome']==v['outcome']
    print('max constraint',max(r['max_constraint'] for r in rows))
