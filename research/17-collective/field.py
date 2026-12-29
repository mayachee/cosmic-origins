"""Scalar on dS2 x four round two-spheres. Dimensionless time T = k t."""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import mpmath as mp
root=Path(__file__).resolve().parent
def save(name,rows):
    with (root/name).open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=rows[0].keys())
        out.writeheader();out.writerows(rows)
def cap_slope(mu,j):
    # Regular Euclidean mode: (tan(chi/2))^j times a hypergeometric function
    with mp.workdps(45):
        h=mp.mpf('.5')+mp.sqrt(mp.mpf('.25')-mp.mpf(mu)**2)
        return float(mp.re(j+mp.mpf(mu)**2/(2*(1+j))*mp.hyp2f1(h+1,2-h,j+2,.5)/mp.hyp2f1(h,1-h,j+1,.5)))
def check_slope(mu,j):
    # Factor out tan(chi/2)^j, integrate the regular remainder from the pole
    d=1.e-6;p=mu**2/(2*(1+j))
    def eq(t,y):return [y[1],mu**2*y[0]-(np.cos(t)+2*j)/np.sin(t)*y[1]]
    z=solve_ivp(eq,[d,np.pi/2],[1+p*d*d/2,p*d],method='DOP853',rtol=1e-12,atol=1e-14)
    assert z.success
    return j+z.y[1,-1]/z.y[0,-1]
def mode(mu,j,end=36,method='DOP853'):
    D=cap_slope(mu,j)
    def eq(t,y):
        c=np.cosh(t);h=np.tanh(t);q=j*j/(c*c)
        A,B,C,F=y[:4]
        return B,-h*B-(mu**2+q)*A,F,-h*F-(mu**2+q)*C,(B*B+q*A*A)/c,(F*F+q*C*C)/c,(B*F+q*A*C)/c
    z=solve_ivp(eq,[0,end],[1/np.sqrt(2*D),0,0,np.sqrt(D/2),0,0,0],method=method,dense_output=True,rtol=1e-12,atol=1e-14)
    assert z.success
    return z
def cov(r,phi):
    s=np.sinh(2*r);u=2*np.sinh(r)**2
    return np.array([u+s*np.cos(phi),u-s*np.cos(phi),s*np.sin(phi)])
def quad(a,b,g):return a*a*g[0]+b*b*g[1]+2*a*b*g[2]
def signal(sol,j,r,phi,t):
    g=cov(r,phi)
    A,B,C,F,I,J,K=sol.sol(t)
    return quad(B,F,g)+j*j/np.cosh(t)**2*quad(A,C,g),I*g[0]+J*g[1]+2*K*g[2]
def parameters():
    lam=.775;a=(np.array([2,4,6,8])/3)**2
    def get(b,L):return (1+np.array([1,1,1,-1])[:len(b)]*np.sqrt(np.maximum(0,1-8*b*L)))/(4*b)
    def root(b,lim):
        L=brentq(lambda L:4*L+np.sum(b*get(b,L)**2)-lam,0,lim,xtol=1e-17)
        return L,get(b,L)
    K,x0=root(a,1/(8*a.max()));L,x3=root(a[:3],.018)
    return lam,a,K,x0,np.r_[x3,0],np.sqrt(L/3)
if __name__=='__main__':
    rows=[]
    for mu in [.1,.25,.5,1.,2.,4.,8.]:
        for j in [0,1,2,4,8]:
            z=mode(mu,j);D=cap_slope(mu,j)
            I,J,K=z.y[-3:,-1];r=.2
            row=dict(mu=mu,j=j,D=D,slope_diff=abs(D-check_slope(mu,j)),I=I,J=J,K=K,abs_difference=abs(I-J),
                relative_difference=abs(I-J)/(I+J),symmetric=signal(z,j,r,0,36)[1],
                rotated=signal(z,j,r,np.pi/2,36)[1],reversed=signal(z,j,r,-np.pi/2,36)[1],
                optimal=2*(np.sqrt(((I+J)/2)**2-K*K)-(I+J)/2))
            rows.append(row)
    save('modes.csv',rows)
    print('Independent initial derivative error',max(r['slope_diff'] for r in rows))
    print('Max |I-J|',max(r['abs_difference'] for r in rows),'relative',max(r['relative_difference'] for r in rows))
    print('minimum symmetric integral',min(r['symmetric'] for r in rows))
    print('reference',rows[15])
    print(parameters())
