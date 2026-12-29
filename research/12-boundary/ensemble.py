from cap import *
import subprocess,os
os.chdir(root)
os.environ.setdefault('OMP_NUM_THREADS','7')
N=1000
seed=12261
rng=np.random.default_rng(seed)
directions=rng.normal(size=(N,4))
directions/=np.linalg.norm(directions,axis=1)[:,None]
directions=np.vstack([directions,-directions])
def batch(eps,res):
    states=[]
    for p in directions:
        y=initial(eps,p)
        states.append(np.r_[np.exp(-2*y[:4]),y[5:9],0.])
    raw=str(2*N)+'\n'+'\n'.join(' '.join(map(str,s)) for s in states+[np.r_[x3,0,0,0,h3,h3]])
    from io import StringIO
    out=subprocess.run(['./ensemble',str(res)],input=raw,text=True,capture_output=True,check=True)
    return np.loadtxt(StringIO(out.stdout),delimiter=',',skiprows=1)[np.argsort(np.loadtxt(StringIO(out.stdout),delimiter=',',skiprows=1)[:,0])]
if __name__=='__main__':
    subprocess.run(['g++','-O3','-std=c++17','-fopenmp','ensemble.cpp','-o','ensemble'],check=True)
    rows=[];summary=[]
    for eps in [.001,.01,.1]:
        r=batch(eps,20);fine=batch(eps,40)
        print('eps',eps,'changes',sum(r[:,1]!=fine[:,1]),'max errors',max(r[:,3]),max(fine[:,3]),flush=True)
        out=fine[:,1]
        print('signs / states',[(sg,i,sum((np.sign(directions.sum(1))==sg)&(out==i))) for sg in [-1,1] for i in [-1,0,3]],flush=True)
        for i,(_,status,t,err,dist) in enumerate(fine):
            rows.append(dict(eps=eps,id=i,pair=i%N,**{f'p{j+1}':z for j,z in enumerate(directions[i])},sum_p=sum(directions[i]),outcome=int(status),stop_time=t,peak_error=err,final_distance=dist))
        summary.append(dict(eps=eps,histories=2*N,three=sum(out==3),contracts=sum(out==-1),unclassified=sum(out==0),pairs_one_success=sum((out[:N]==3)^(out[N:]==3)),pairs_both_success=sum((out[:N]==3)&(out[N:]==3)),changes=sum(r[:,1]!=fine[:,1]),max_error=max(fine[:,3])))
    save('ensemble.csv',rows);save('summary.csv',summary)
