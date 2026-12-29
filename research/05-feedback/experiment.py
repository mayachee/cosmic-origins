from pathlib import Path
import ctypes as ct
import csv, subprocess, numpy as np
HERE=Path(__file__).resolve().parent
def compile_kernel():
    subprocess.run(['g++','-O3','-std=c++17','-fopenmp','-fPIC','-shared',str(HERE/'solver.cpp'),'-o',str(HERE/'solver.so')],check=True)
    lib=ct.CDLL(str(HERE/'solver.so'))
    ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    lib.solve.argtypes=[ct.c_int,ptr,ptr,ct.c_int,ct.c_double,ct.c_double,ct.c_double,ct.c_int,ct.c_double,ct.c_double,ptr]
    lib.solve.restype=None
    return lib
def run(lib,threshold,offsets,a,sigma=1.,mode=0,step=.05,end=14.,refresh=100.):
    n=len(threshold)
    assert threshold.shape==(n,9) and offsets.shape[0]==n and offsets.shape[2:]==(9,9)
    out=np.zeros((n,10))
    lib.solve(n,threshold,offsets,offsets.shape[1],refresh,a,sigma,mode,step,end,out)
    assert np.isfinite(out).all()
    return out
def write(name,rows):
    with (HERE/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def summary(a,name,sigma,step,end,r,base):
    k=r[:,0]; n=len(k); fourth=k>=4
    def diff(test):
        v=test(k).astype(float)-test(base[:,0]).astype(float)
        return v.mean(),v.std(ddof=1)/np.sqrt(n)
    d3,se3=diff(lambda z:z==3)
    d4,se4=diff(lambda z:z>=4)
    vals=r[fourth,2]
    return dict(a=a,model=name,sigma=sigma,step=step,end=end,runs=n,exact3=(k==3).mean(),
                at_least3=(k>=3).mean(),at_least4=fourth.mean(),fourth_given_three=fourth.sum()/max(1,(k>=3).sum()),
                delta3=d3,se3=se3,delta4=d4,se4=se4,n4=fourth.sum(),before_any_doubles=(vals<2).mean(),
                before_all_three_double=(r[fourth,4]<2).mean(),before_any_grows10pct=(vals<1.1).mean(),
                median_max_at_fourth=np.median(vals),median_third_at_fourth=np.median(r[fourth,4]),
                median_time4=np.median(r[fourth,3]),exactly_three_doubled=(r[:,1]==3).mean(),
                **{f'count{i}':int(np.sum(k==i)) for i in range(10)})
def main():
    lib=compile_kernel()
    n=12000
    T=np.random.default_rng(310729).exponential(size=(n,9))
    B=np.random.default_rng(9137).random((n,20,9,9))**2
    fixed=B[:,:1].copy()
    rows=[]
    for a in [.2,.45,.6,.8,1.,1.5,2.]:
        base=run(lib,T,fixed,a)
        cases=[('averaged',1.,0,100.),('fixed',1.,1,100.),('fixed',.3,1,100.),('remixed',.3,1,1.),('loss_only',.3,2,100.)]
        for name,width,m,f in cases:
            r=base if not m else run(lib,T,B if f==1. else fixed,a,width,m,refresh=f)
            row=summary(a,name,width,.05,14.,r,base)
            rows.append(row)
            print(a,name,width,*[round(float(row[k]),5) for k in ('exact3','at_least4','fourth_given_three','median_max_at_fourth','before_any_doubles')],flush=True)
    write('comparison.csv',rows)
    tests=[]
    for du,end in [(.025,14.),(.0125,14.),(.05,20.)]:
        b=run(lib,T,fixed,.6,step=du,end=end)
        for m in [0,1,2]:
            width=.3 if m else 1.
            z=b if not m else run(lib,T,fixed,.6,width,m,du,end)
            tests.append(summary(.6,['averaged','fixed','loss_only'][m],width,du,end,z,b))
    write('checks.csv',tests)
if __name__=='__main__':main()
