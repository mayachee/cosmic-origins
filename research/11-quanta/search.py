import numpy as np
from test import solve
flux=np.array([2,4,6,8])
a=(flux/3)**2
lam=.775
def init(x,v):
 v=v-v.mean(axis=0)
 h=np.sqrt((lam+(a[:,None]*x**2-x).sum(axis=0)+(v*v).sum(axis=0))/36.)
 return np.vstack([x,h,h+v])
def f(y):
 x=y[:4];h=y[4];b=y[5:];w=a[:,None]*x*x
 L=(lam-w.sum(0))/4;theta=h+2*b.sum(0)
 return np.vstack([-2*x*b,L-theta*h,L+2*w-x-theta*b])
def step(y,h):
 k=f(y);u=f(y+h*k/2);v=f(y+h*u/2);l=f(y+h*v)
 return y+h/6*(k+2*u+2*v+l)
if __name__=='__main__':
 z=np.random.default_rng(112358).standard_normal((4,1500))
 for r in [1.5,2.,2.5,3.]:
  y=init(np.ones_like(z)/r**2,z)
  for n,dt in [(200,.01),(1960,.05)]:
   for _ in range(n):y=step(y,dt)
  count=(y[:4]>.01).sum(0)
  print(r,np.bincount(count,minlength=5),np.isfinite(y).all(),flush=True)
  for i in range(4):
   if i in count:
    j=np.where(count==i)[0][0];print(i,j,np.round(y[:,j],4),flush=True)
