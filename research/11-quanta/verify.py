from evolve import *
from scipy.integrate import solve_ivp
def adaptive(flux,m,z,record=False):
    a=(np.asarray(flux)/m)**2
    ini=initial(a[:,None],z[:,None])[:,0]
    def rhslog(t,Y):
        b=np.exp(-2*Y[:4]);q=Y[5:9];H=Y[9];theta=H+2*q.sum()
        pressure=np.dot(a,b*b)
        L=(LAM-pressure)/4
        return np.r_[q,H,L+2*a*b*b-b-theta*q,L-theta*H]
    def turn(t,y):return y[9]+2*y[5:9].sum()+2
    turn.terminal=True;turn.direction=-1
    t=np.linspace(0,200,801) if record else None
    sol=solve_ivp(rhslog,[0,200],np.r_[np.full(4,np.log(2.)),0.,ini[5:],ini[4]],t_eval=t,events=turn,method='DOP853',rtol=3.e-11,atol=1.e-13)
    assert sol.success
    if len(sol.t_events[0]):return -2,sol.t_events[0][0],None
    y=sol.y[:,-1]
    state=np.r_[np.exp(-2*y[:4]),y[9],y[5:9]]
    return classify(state[:,None],flux,m)[0],state,sol
def check():
    P=np.loadtxt(root/'permutations.csv',delimiter=',',skiprows=1)
    rows=[];errs=[]
    for j,z in enumerate(VEL.T):
        d,w,sol=adaptive(MIX,3,z,True)
        assert d==P[j,0]
        errs.append(abs(w-P[j,7:16]).max())
        for t,y in zip(sol.t,sol.y.T):
            rows.append(dict(assignment=j+1,d=d,time=t,flat=np.exp(y[4]),**{f'R{i+1}':np.exp(y[i]) for i in range(4)}))
    save('histories.csv',rows)
    print('24 adaptive comparisons passed. Worst state discrepancy',max(errs),flush=True)
    for label,f,m in [('neighbor',(9,10,11,10),10),('mixed',MIX,3)]:
        p=np.loadtxt(root/(label+'.csv'),delimiter=',',skiprows=1)
        stop=np.flatnonzero(p[:,0]==-2);times=[]
        for i in stop:
            d,t,_=adaptive(f,m,p[i,3:7])
            assert d==-2
            times.append(dict(draw=int(i),crossing_time=t))
        if times:save('contraction-times.csv',times)
        print(label,'adaptive contraction checks',len(times),flush=True)
        y,err,_=integrate(f,m,p[:,3:7].T,2)
        diff=sum(classify(y,f,m)!=p[:,0])
        print(label,'half-step differences',diff,'worst constraint error',err.max(),flush=True)
        assert diff==0
if __name__=='__main__':check()
