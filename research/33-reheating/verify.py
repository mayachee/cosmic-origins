"""Cross checks in alternative variables and with alternative solvers."""
from constraints import *
def in_efolds(TR):
    # Independent integration in log(a/a_end), carrying X and radiation comoving energies.
    gamma=sqrt(C/3)*TR**2/M
    def rhs(n,y):
        x,z,u=y
        F=x*exp(-3*n)+z*exp(-4*n)
        rate=gamma/(HI*sqrt(F))
        return [-rate*x,rate*x*exp(n),rate]
    def end(n,y):return y[2]-45
    end.terminal=True
    sol=solve_ivp(rhs,(0,50),[1,0,0],events=end,method='Radau',rtol=3e-10,atol=1e-15)
    assert sol.status==1
    x,z,u=sol.y[:,-1]
    return 4/3*C**.25*(rhoi*z)**.75
def in_x(m,sv,delta=YB/c,mid=.17):
    def rhs(x,y):
        ent,ht,d=bath(m/x,mid)
        eq=m**3*kn(2,x)/(2*pi*pi*x*ent)/delta
        return [-d*ent*sv*delta/(ht*x)*(y[0]*(y[0]+1)-eq*eq)]
    x=8.
    e=m**3*kn(2,x)/(2*pi*pi*x*bath(m/x,mid)[0])/delta
    sol=solve_ivp(rhs,(x,1e6),[(sqrt(1+4*e*e)-1)/2],rtol=5e-10,atol=1e-15,method='BDF')
    assert sol.success
    y=sol.y[0,-1]
    # Tail at fixed low-temperature g, absent inverse processes
    s,H,d=bath(m/1.e6,mid)
    r=y/(1+y)*exp(-s*sv*delta/H)
    return 2*r/(1+r)
a=np.loadtxt('reheat.csv',delimiter=',',skiprows=1)
errs=[]
for tr in [1e4,1e5,1e6,1e7,1e8]:
    calc=evolve(tr)
    errs.append(abs(in_efolds(tr)/calc[4]-1))
    assert abs(evolve(tr,calc[7])[8]-.001)<1e-12
    assert abs(calc[6]*calc[5]*c/YB-1)<1e-12
print('Alternate integration in scale factor versus time. Largest entropy relative error',max(errs))
assert max(errs)<1e-8
table=np.loadtxt('matched.csv',delimiter=',',skiprows=1)
err=[]
for m,mid,sv,cc,net,anti,f,ratio,p,cap in table:
    assert abs(f-(1-m/(c*m0)))<1e-7
    assert abs(ratio-R)<1e-6 and abs(p-f*(1-f/2)*cc/m)<1e-32
    if mid==.17:err.append(abs(in_x(m,sv,net,mid)-f))
print('Largest absolute pair-fraction error, independent abundance solver',max(err))
assert max(err)<1e-5
sweep=np.loadtxt('relics.csv',delimiter=',',skiprows=1)
assert np.all(sweep[:,5]>=sweep[:,0]/(c*mp)-1e-12)
print('PASS',len(a),'thermal histories read,',len(table),'density fits,',len(sweep),'freeze-out rows checked against lower bound.')
