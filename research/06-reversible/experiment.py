import ctypes as ct,subprocess,csv
import numpy as np
from pathlib import Path
P=Path(__file__).resolve().parent
def compile_solver():
    subprocess.run(['g++','-O3','-std=c++17','-fopenmp','-fPIC','-shared',str(P/'gas.cpp'),'-o',str(P/'gas.so')],check=True)
    lib=ct.CDLL(str(P/'gas.so'))
    d,i=ct.c_double,ct.c_int
    lib.solve.argtypes=[i,d,d,i,d,i,d,d,d,d,np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')]
    lib.solve.restype=None
    return lib
def run(lib,a=.6,T=.12,law=1,pert=0.,initial=0,step=.05,end=50.,budget=4.,n=12000,kick=0.):
    assert n>0 and a>0 and T>0 and law in range(4) and 0<=initial<=9 and end>=14
    z=np.zeros((n,10))
    lib.solve(n,a,T,law,pert,initial,step,end,budget,kick,z)
    assert np.isfinite(z).all() and z[:,6].max()<.01
    k=z[:,0].astype(int)
    dist=np.bincount(k,minlength=10)
    record=dict(a=a,T=T,law=['one_way','exponential','power','constant_prefactor'][law],
      perturb=pert,initial=initial,step=step,end=end,budget=budget,n=n,mode=dist.argmax(),
      p3=dist[3]/n,mean=k.mean(),any_return=np.mean(z[:,2]>0),
      mean_recreations=z[:,2].mean(),last90=np.quantile(z[:,3],.90),
      three_at14=np.mean(z[:,4]==3),three_doubled_at14=np.mean(z[:,5]==3),
      after14=np.mean(z[:,3]>14),uncertified=int(sum(z[:,8]==0)),max_B_excess=z[:,6].max(),
      **{'count'+str(j):v for j,v in enumerate(dist)})
    print(a,T,record['law'],pert,initial,step,budget,'mode P3 mean returns',dist.argmax(),round(dist[3]/n,4),round(k.mean(),3),round(z[:,2].mean(),3),'uncertified',record['uncertified'],flush=True)
    return record,z
def save(file,rows):
    with (P/file).open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':
    lib=compile_solver()
    rows=[]
    for a in (.2,.45,.6,.8,1.,1.5,2.,3.,4.):
        rows.append(run(lib,a=a)[0])
    save('strengths.csv',rows)
    tests=[]
    for a in (.6,1.,2.):
        for params in [dict(law=0),dict(law=2),dict(law=3),dict(T=.06),dict(T=.24),dict(budget=1.),dict(budget=12.),dict(pert=.01)]:
            tests.append(run(lib,a=a,**params)[0])
    save('sensitivity.csv',tests)
    save('seeds.csv',[run(lib,a=1.,initial=i)[0] for i in range(1,6)])
    save('convergence.csv',[run(lib,a=1.,step=s)[0] for s in (.025,.0125)])
