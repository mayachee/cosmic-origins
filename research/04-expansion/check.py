"""Event-resolved check integrating B independently, and rational proof cross-check."""
import numpy as np
from scipy.integrate import solve_ivp
from math import exp, sqrt, comb
from expansion import run
from bound import certificate,coefficients,OUT
import csv

def adaptive(th,a=.6,end=14.,extra=0.,eta=1.,save=False):
    y=np.r_[np.zeros(18),36+extra,0.]
    u=0.; cleared=np.zeros(9); error=0.; examples=[]
    for j in [*np.argsort(th),-1]:
        def rhs(u,y):
            x,p,B=y[:9],y[9:18],y[18]
            P=2*(1+eta)*np.exp(-x)*cleared
            return np.r_[p, .5*(P/B-(1-p@p)*p),-B*(p@p),2*a*exp(-u/2)/sqrt(B)]
        def jump(u,y):
            return y[19]-th[j]
        jump.terminal=True
        sol=solve_ivp(rhs,(u,end),y,events=jump if j>=0 else None,rtol=1.e-10,atol=1.e-12,method='DOP853',
                      dense_output=save,max_step=1.)
        assert sol.success
        if save:
            grid=np.linspace(u,sol.t[-1],max(2,int((sol.t[-1]-u)*10)))
            for w,row in zip(grid,sol.sol(grid).T):
                examples.append([w,int(cleared.sum()),*np.exp(row[:9]),row[18],row[19]])
        energy=extra+np.sum(4+2*(1+eta)*(np.exp(-sol.y[:9])-1)*cleared[:,None],axis=0)
        error=max(error,np.max(np.abs(sol.y[18]*(1-(sol.y[9:18]**2).sum(axis=0))-energy)))
        y=sol.y[:,-1];u=sol.t[-1]
        if sol.status==0:break
        cleared[j]=1
    if save:
        with (OUT/'one-history.csv').open('w',newline='') as f:
            csv.writer(f).writerows([['u','unwound',*[f'R{i}' for i in range(1,10)],'B','accumulated_hazard'],*examples])
    return cleared.sum(),np.exp(y[:9]),error

if __name__=='__main__':
    cap,_=certificate()
    for k in range(9):
        assert (18-k)**2>=36*(9-k)
    rng=np.random.default_rng(310729)
    th=rng.exponential(size=(96,9))
    k,r,h=run(.6,th)
    answers=[adaptive(t) for t in th]
    err=max(t[2] for t in answers)
    diff=max(np.max(abs(answers[i][1]-r[i])) for i in range(len(th)))
    disagreements=sum(answers[i][0]!=k[i] for i in range(len(th)))
    assert err<1e-7 and diff<.05 and disagreements==0
    print('96 independently integrated histories. Count disagreements:',disagreements)
    print('Maximum constraint error and maximum absolute radius difference:',err,diff)
    i=next(j for j in range(len(k)) if k[j]==3)
    print('Illustrative history selected for three releases, zero-based row',i)
    print('At u=14:',answers[i][1])
    print('At u=100:',adaptive(th[i],end=100,save=True))
