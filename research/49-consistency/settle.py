"""A homogeneous trajectory test. Does not recalculate spatial probabilities."""
import numpy as np
from math import cos, sin, cosh, tanh, acosh, exp, log, degrees, radians
from scipy.integrate import solve_ivp
from test49 import out,bg,eval_model,z0,m,c,target
from csv import DictReader,writer

H=bg.HI
xs=acosh(H*bg.ai*exp(.5))
def roll(F,a,vel,step):
    # Stable stage m_stable=H, zero uniform source and initial S=0.
    u=solve_ivp(lambda t,y:(y[1],-3*tanh(t)*y[1]-y[0]),(-xs,xs),[0.,vel],
                method='DOP853',atol=1e-15,rtol=1e-12)
    assert u.success
    z=cos(a)
    kappa=m*m*z0/z
    def ode(t,y):
        return y[1],-3*tanh(t)*y[1]+2*kappa/H**2*sin(y[0])*(cos(y[0])-z)
    t_end=acosh(H*bg.ai*exp(46.55831900718434))
    first=solve_ivp(ode,(xs,xs+10),u.y[:,-1]/F,rtol=1e-11,atol=1e-31,
                    method='DOP853',max_step=step,dense_output=True)
    last=solve_ivp(ode,(xs+10,t_end),first.y[:,-1],rtol=1e-11,atol=1e-15,
                   method='DOP853',max_step=step,dense_output=True)
    assert first.success and last.success
    x=np.linspace(xs,t_end,12001)
    theta,velx=np.hstack((first.sol(x[x<=xs+10]),last.sol(x[x>xs+10])))
    # Specific energy E/F^2 decreases after release. Once inside this
    # interval and below both edge energies, the field cannot exit.
    energy=.5*(H*velx)**2+kappa*(np.cos(theta)-z)**2
    edge=min(kappa*(cos(a*r)-z)**2 for r in [.99,1.01])
    assert max(np.diff(energy))<1e-10
    ok=(energy<edge)&(np.abs(abs(theta)-a)<.01*a)
    if vel==0:
        assert np.all(theta==0.)
        return 0.,None
    assert ok.any() and ok[ok.argmax():].all()
    assert abs(theta[-1]-np.sign(vel)*a)<1e-9
    return theta[-1],log(cosh(x[ok.argmax()])/cosh(xs))
if __name__=='__main__':
    with (out/'refits.csv').open() as file, (out/'settling.csv').open('w',newline='') as f:
        wr=writer(f)
        wr.writerow(['angle_deg','initial_dSdx_GeV','end_angle_deg','efolds_after_release_for_1pct_trap','YB_ratio_at_end'])
        for row in DictReader(file):
            r={key:float(value) for key,value in row.items()}
            a=radians(r['angle_deg'])
            for vel in [0.,.1,-.1,.0001,-.0001]:
                theta,n=roll(r['F_GeV'],a,vel,.05)
                theta2,n2=roll(r['F_GeV'],a,vel,.025)
                assert abs(theta2-theta)<1e-10 and (n is None or abs(n-n2)<.01)
                ratio=0. if vel==0 else -c*r['YN']*eval_model(r['g'],r['X_GeV'],theta)[0]/target
                assert abs(ratio-np.sign(vel))<1e-8
                wr.writerow([degrees(a),vel,degrees(theta),n,ratio])
                print(degrees(a),vel,degrees(theta),n,ratio,flush=True)
    print('PASS')
