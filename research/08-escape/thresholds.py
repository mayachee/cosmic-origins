"""Balance test for a fixed late occupation pattern. k is a momentum scale."""
from scipy.optimize import brentq
from math import hypot,sqrt,cos,pi
import numpy as np
from report import save
def critical(d):
    n=9-d
    if d==1:return 0.
    t=brentq(lambda t:8-2*(n-4)*t*t+8*d/n/hypot(1,t),0,10)
    return 3/sqrt(n)*2*(d-1)*t/(8+2*(n-4)*t*t+8*d/n*hypot(1,t))
def force(d,k,Q,b):
    n=9-d;c=k*sqrt(n)/3;x=b*b-1
    return (Q+(8*d/n*c+(8*c*c+2*(n-4)*x*x-2*(d-1)*x)/hypot(c,x))/b)/8
def direct(d,k,Q,b):
    n=9-d;p=k*sqrt(n)/3/b;e=hypot(p,b-1/b)
    E=Q+d*p+n*e
    P=p*p/n*(d/p+n/e)-(b*b-b**-2)/e
    return P+(E-n*P)/8
if __name__=='__main__':
    rng=np.random.default_rng(47)
    rows=[]
    for d in range(1,5):
        c=critical(d)
        rows.append(dict(large=d,compact=9-d,k_ceiling=c))
        for j in range(200):
            params=[d,rng.uniform(.01,2),rng.uniform(0,2),rng.uniform(.1,8)]
            assert abs(force(*params)-direct(*params))<1e-12
        print(d,c)
        if c>.25:
            r=brentq(lambda b:force(d,.25,0,b),1,1.12 if d==4 else 1.15)
            print('First balance at k=.25 and Q=0',r, 'slope',(force(d,.25,0,r+1e-6)-force(d,.25,0,r-1e-6))/2e-6)
    y=2*cos(pi/9);t=sqrt(y*y-1)
    assert abs(critical(3)-sqrt(1.5)*t/(2+t*t+y))<1e-12
    save('balance',rows)
