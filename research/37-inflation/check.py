"""Cross check in scale factor with inverse squared field amplitude."""
import memory as m
from math import exp, sqrt, isclose
from scipy.integrate import solve_ivp
bg=m.bg
rates=[1,10,100]
def rhs(n,v):
    x,z,u,L,J,*q=v
    H=bg.HI*sqrt(x*exp(-3*n)+z*exp(-4*n))
    step=m.gamma/H
    T=(bg.rhoi*max(z,0)/bg.C)**.25*exp(-n)
    r=(T/m.tc)**2-1
    dq=[2*k*step*(1+r*t) if r>0 else 0. for k,t in zip(rates,q)]
    return [-x*step,x*step*exp(n),step,step*exp(-n),max(r,0)*step,*dq]
def cool(n,v):
    return (bg.rhoi*max(v[1],0)/bg.C)**.25*exp(-n)-m.tc
cool.direction=-1
def end(n,v):
    return v[2]-m.u99
end.terminal=True
s=solve_ivp(rhs,(0,12),[1.,0.,0.,0.,0.,1.,1.,1.],rtol=2e-11,atol=1e-15,events=[cool,end],max_step=.02,method='DOP853')
assert s.success and all(len(e)==1 for e in s.t_events)
cooled,final=[v[0] for v in s.y_events]
d=(final[3]-cooled[3])*bg.H0*m.stretch/(m.gamma*m.radius)
for name,a,b in [('cooling',cooled[2],m.down),('light reach',d,m.reach(m.u99)),('damping exponent',cooled[4],m.J)]+[(f'field k={k}',1/sqrt(q),m.hot(k)) for k,q in zip(rates,cooled[5:])]:
    print(name,a,b,'rel. diff',abs(a/b-1))
    assert isclose(a,b,rel_tol=1e-6)
assert isclose(m.cover,1/(sqrt(.001)*m.radius*bg.ai*bg.HI),rel_tol=1e-10)
print('PASS. Geometry, causal reach and deterministic damping. Assumptions shared across numerical checks.')
