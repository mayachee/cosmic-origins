from dynamics import *
from scipy.integrate import solve_ivp
from math import sqrt
def casimir():
    rows=[]
    for C in [-1.,-.1,0.,.1,1.]:
        xs=np.roots([8*C/3,0,0,5,-4,.775])
        for x in sorted(r.real for r in xs if abs(r.imag)<1e-9 and r.real>0):
            W=x**3*(.775-3*x+3*x*x+C*x**5)
            second=3*x**2*(-4+10*x+40*C*x**4/3)
            rows.append(dict(C=C,x=x,R=1/sqrt(x),potential=W,second_derivative_x=second,radial_minimum=int(second>0)))
    save('vacuum-sensitivity.csv',rows)
if __name__=='__main__':
    casimir()
    lam=.775
    z=np.loadtxt(root/'starting-draws.csv',skiprows=1,delimiter=',').T
    w=np.loadtxt(root/'final-states.csv',skiprows=1,delimiter=',').T
    s=w[0]==3
    v=init(lam,1,z)[5:]
    res=[]
    for j in range(5):
        a=(v<0).sum(0)==j
        res.append(dict(spheres_initially_contracting=j,number=int(a.sum()),three_expanding=int((a&s).sum())))
    save('initial-rates.csv',res)
    print('3D outcomes by contracting sphere count',res)
    print('Index of expanding sphere in 3D outcomes, histogram',np.bincount(np.argmin(w[1:5,s],axis=0)))
    print('Initially fastest sphere later expanded',np.sum(np.argmax(v[:,s],axis=0)==np.argmin(w[1:5,s],axis=0)))
    x,h=fixed(lam,3)
    print('inverse radius squared, radius, H, collective and differential coefficients',x,1/sqrt(x),h,x*(5*x-2),x*(8*x-2))
    # Independently integrate log radii and the flat log-scale, using an adaptive solver.
    def log_rhs(t,y):
        X=np.exp(-2*y[:4]);rates=y[5:];theta=rates[4]+2*sum(rates[:4])
        L=(lam-X@X)/4
        return np.r_[rates,np.r_[L+2*X**2-X,L]-theta*rates]
    examples=[]
    ids=np.r_[np.flatnonzero(s)[:6],np.flatnonzero(~s)[:6]]
    for i in ids:
        y0=np.r_[[np.log(2.)]*4,0,v[:,i],init(lam,1,z[:,i:i+1])[4,0]]
        sol=solve_ivp(log_rhs,(0,200),y0,method='DOP853',rtol=1e-11,atol=1e-13,t_eval=np.linspace(0,200,801))
        assert sol.success
        y=sol.y[:,-1]
        state=np.r_[np.exp(-2*y[:4]),y[9],y[5:9]]
        assert max(abs(state-w[1:10,i]))<1e-7
        if i in (165,0):
            for t,q in zip(sol.t,sol.y.T):
                examples.append(dict(draw=int(i),time=t,flat=np.exp(q[4]),**{f'R{j+1}':np.exp(q[j]) for j in range(4)},**{f'H{j+1}':q[j+5] for j in range(5)}))
    save('trajectories.csv',examples)
    print('DOP853 in log radii agreed on all 12 final states.')
    refined,err=evolve(lam,1,z,scale=2)
    b=refined[200]
    print('Halved-step max constraint residual',max(err),'classification differences',sum(classify(b,lam)!=w[0]))
    assert np.array_equal(classify(b,lam),w[0])
