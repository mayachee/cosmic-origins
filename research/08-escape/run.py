import subprocess as sp,os
from pathlib import Path
root=Path(__file__).resolve().parent
os.chdir(root)
Path('runs').mkdir(exist_ok=True)
os.environ.setdefault('OMP_NUM_THREADS','7')
K=[.1,.25,.5]
G=[.2,.4,.6,1.,1.6]
def run(file,n,k,g,res=64,T=.05,base=100001,trace=0,last=9):
    with open('runs/'+file+'.csv','w') as f:
        sp.run(['./gas',*map(str,(n,k,g,res,T,base,trace,last))],stdout=f,check=True)
if __name__=='__main__':
    sp.run(['g++','-O3','-std=c++17','-fopenmp','gas.cpp','-o','gas'],check=True)
    for k in K:
        for g in G:
            print(k,g,flush=True)
            run(f'k{k}_g{g}',2000,k,g)
    for k in K:
        run(f'sym{k}',1,k,0,trace=1)
        run(f'fine{k}',500,k,.4,res=128)
        run(f'late{k}',2000,k,.4,last=14)
        run(f'irreversible{k}',2000,k,.4,T=0)
    for k in K:
        run('extended'+str(k),2000,k,.4,last=24)
    for seed in [100002,100005]:
        run('trace'+str(seed),1,.1,.4,last=24,base=seed,trace=1)
