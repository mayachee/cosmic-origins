from grid import *
import csv
data=np.loadtxt(root/'trials.csv',delimiter=',',skiprows=1)
def label(p):return np.where(p==0,1,np.where(p==1,-1,0))
def summary(name,d):
    tags=label(d[:,11])
    print(name,len(d),'all negative, all positive, mixed, all sites protected, changed category since exit',
          sum(tags==-1),sum(tags==1),sum(tags==0),sum(d[:,12]==1),sum(tags!=label(d[:,7])),flush=True)
    assert np.all((d[:,6]>d[:,10])&(d[:,10]>d[:,14]))
summary('base',data)
print('starting, separation & end uniform counts',*[np.sum(label(data[:,j])!=0) for j in [3,7,11]])
print('worst final guard-adjusted energy',np.max(data[:,13]))
with open(root/'sensitivity.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['variant']+header.split(','))
    for name,kw,count in [('half_dt',dict(dt=.0075),40),('finer',dict(n=61,h=.0125,dt=.0075),24),('earlier',dict(fraction=.03),64),('later',dict(fraction=.3),64),('new_state',dict(state='massless'),64),('steeper',dict(mu=12.),64),('extended',dict(end=8.),24)]:
        d=np.array([trial(seed,**kw) for seed in range(40000,40000+count)])
        for row in d:w.writerow([name,*row])
        summary(name,d)
        print('same seeds baseline uniform, final category changes vs base, mean absolute fraction change',
              np.sum(label(data[:count,11])!=0),np.sum(label(d[:,11])!=label(data[:count,11])),np.mean(abs(d[:,11]-data[:count,11])),flush=True)
print('PASS. Sampled energy ordering. Sensitivity statistics are diagnostics, not convergence proofs.')
