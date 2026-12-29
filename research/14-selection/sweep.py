from model import *
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
def job(arg):
    d,i,eps,eta=arg
    return dict(index=i,**run(d,directions()[i],eps,eta))
if __name__=='__main__':
    tasks=[(d,i,e,1e-4) for d in flux for e in [1.e-7,1.e-6,1.e-5,1.e-4,1.e-3] for i in range(26)]
    with ProcessPoolExecutor(max_workers=5) as pool:
        rows=[]
        for r in pool.map(job,tasks):
            rows.append(r)
            if len(rows)%26==0:print(r['d'],r['eps'],Counter(s['outcome'] for s in rows[-26:]),flush=True)
    save('sweep.csv',rows)
    print(max(r['constraint'] for r in rows),max(r['balance'] for r in rows))
