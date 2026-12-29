from model import *
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
import csv
def classify(d,y):
    if d!=9:return None,1.
    x=np.exp(-2*y[:4]);i=np.argmax(x)
    target=setup(7)[-1].copy()
    target[[0,i]]=target[[i,0]]
    target[[4,4+i]]=target[[4+i,4]]
    error=max(abs(np.r_[x,y[5:10]]-target))
    return i+1,error
def check(r):
    v=np.array([float(r[f'v{i}']) for i in range(1,5)])
    d=int(r['d'])
    row,z=run(d,v,float(r['eps']),float(r['eta']),method='RK45',tol=1e-11,history=True)
    assert row['outcome']==r['outcome']
    if row['outcome']=='other':
        sphere,dist=classify(d,z.y[:,-1])
        assert dist<1e-6
        row.update(finite_sphere=sphere,seven_error=dist)
    else:row.update(finite_sphere='',seven_error='')
    row.update(index=r['index'],time_difference=abs(row['t_end']-float(r['t_end'])))
    return row
def job(t):
    d,e,i,v,eta=t
    return dict(index=i,**run(d,v,e,eta))
def benchmark(d):
    return np.prod(setup(d)[3])/np.prod(setup(3)[3])*1e-4
if __name__=='__main__':
    with open(root/'sweep.csv') as f:rows=list(csv.DictReader(f))
    sample=[r for r in rows if r['outcome']=='other' or int(r['index']) in (3,19)]
    with ProcessPoolExecutor(max_workers=5) as pool:
        reruns=list(pool.map(check,sample));save('reruns.csv',reruns)
        print('RK45 checks',len(reruns),'max time change',max(r['time_difference'] for r in reruns),flush=True)
        U=np.random.default_rng(1427).normal(size=(52,3))
        dirs=(U/np.linalg.norm(U,axis=1)[:,None])@B.T
        tasks=[(d,e,i,v,benchmark(d)) for d in flux for e in [1e-5,1e-4] for i,v in enumerate(dirs)]
        rows=[]
        for row in pool.map(job,tasks):
            rows.append(row)
            if len(rows)%52==0:print(row['d'],row['eps'],row['eta'],Counter(r['outcome'] for r in rows[-52:]),flush=True)
    save('alternative.csv',rows)
