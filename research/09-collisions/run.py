from pathlib import Path
import os,subprocess
os.chdir(Path(__file__).resolve().parent)
os.environ.setdefault('OMP_NUM_THREADS','7')
Path('runs').mkdir(exist_ok=True)
models={'baseline':(0,1),'mixed':(1,.3),'aligned':(2,.3),'cutoff':(3,1),'narrow':(1,.1),'wide':(1,1)}
def run(label,g,n=2000,res=64,seed=100001,trace=0,end=24,tag=''):
    law,width=models[label]
    args=[n,.25,g,res,.05,seed,trace,end,law,width]
    with open('runs/'+tag+label+'_'+str(g)+'.csv','w') as f:
        subprocess.run(['./gas',*map(str,args)],stdout=f,check=True)
if __name__=='__main__':
    subprocess.run(['g++','-O3','-std=c++17','-fopenmp','-Wall','gas.cpp','-o','gas'],check=True)
    for model in models:
        for g in ([.4] if model in ('narrow','wide') else [.2,.4,.6,1.,1.6]):
            print(model,g,flush=True)
            run(model,g)
    for model in ('baseline','mixed','aligned','cutoff'):
        run(model,.4,n=500,res=128,tag='fine_')
