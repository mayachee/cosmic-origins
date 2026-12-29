"""Three autonomous detectors. Time is tau = J t / hbar."""
import csv, math
import numpy as np
from scipy.special import j1
import mpmath as mp

KAPPA=1.821014181218741e-8
WEAK=KAPPA/2
LENGTHS=[2,4,8,16,32,64,128,0]  # zero denotes a semi-infinite path
TIMES=np.arange(1501)/50

def amplitude(L,t):
    t=np.asarray(t,dtype=float)
    if L==0:
        return np.divide(j1(2*t),t,out=np.ones_like(t),where=t!=0)
    assert L>=2
    k=np.pi*np.arange(1,L+1)/(L+1)
    return np.cos(2*t[...,None]*np.cos(k)) @ (2*np.sin(k)**2/(L+1))

def marked(L,t):
    return np.clip(1-amplitude(L,t)**2,0,1)**3

def visibility(d,kind='sine'):
    assert d>=1
    return {'sine': math.cos(math.pi/(d+1)) if d>1 else 0.,
            'uniform': 1-1/d, 'mixed': 0.}[kind]

def bias(x,d,kind,phase,marks):
    return x/(1+x*x)*visibility(d,kind)**3*math.cos(phase)*marks

def copies(x,target='0.95'):
    with mp.workdps(70):
        x,p=mp.mpf(str(x)),mp.mpf(target)
        if x==1: return 1
        return int(mp.ceil(mp.log(4*p*(1-p))/(2*mp.log(abs((1-x*x)/(1+x*x))))))

if __name__=='__main__':
    with open('history.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['tau']+['marks_'+str(L or 'infinite') for L in LENGTHS])
        w.writerows(zip(TIMES,*[marked(L,TIMES) for L in LENGTHS]))
    with open('scores.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['L_0_is_infinite','tau','x','d','reference','degrees','marks','advantage'])
        for L in LENGTHS:
            for t in [0,1.5,5,10,20,30]:
                m=marked(L,t)
                for x in [WEAK,0.3,1]:
                    for d in [1,2,4,8,16,32]:
                        for kind in ['sine','mixed','uniform']:
                            for a in [0,45,90,180]:
                                w.writerow([L,t,x,d,kind,a,m,bias(x,d,kind,math.radians(a),m)])
    print('d = 8, V^3 =',visibility(8)**3)
    for x in [WEAK,0.3,1]:
        b=bias(x,8,'sine',0,1)
        print(f'x={x}, full-write bias={b}, success={.5+b}, ideal copies for 95%={copies(x)}')
    print('L=64 amplitude error bound through tau=20:',2*40**128/math.factorial(128))
    for t in [1.5,5,10,15,20]:
        print('tau',t,'P(all marked) for L=8,64,infinite:',*[marked(l,t) for l in [8,64,0]])
