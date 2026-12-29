from math import sqrt,isqrt
from fractions import Fraction as Q
from scipy.optimize import brentq
from itertools import combinations as sub
def scan(N,m=10,lam=Q(31,40)):
 def rec(pre,gap):
  if len(pre)==N:yield pre;return
  remaining=N-len(pre)
  b=Q(m*m*(2*remaining+4-N),8)/gap
  for n in range(pre[-1] if pre else 1,isqrt((b.numerator-1)//b.denominator)+1):
   g=gap-Q(m*m,4*n*n)
   if g>0:yield from rec(pre+(n,),g)
 yield from rec((),lam)
def solve(ns,m=10,lam=.775):
 a=[(n/m)**2 for n in ns]
 def val(L):
  return 4*L+sum((1+sqrt(1-8*b*L))**2/(16*b) for b in a)
 def slope(L):
  return 4-sum((1+1/sqrt(1-8*b*L))/2 for b in a)
 p=brentq(slope,0,(1-1e-12)/(8*max(a)))
 if val(0)<lam<val(p):return brentq(lambda L:val(L)-lam,0,p)
if __name__=='__main__':
 for m in [1,2,3,4,5,10,20]:
  print('m',m);D={}
  for N in range(1,4):
   c=list(scan(N,m));D[N]=[s for s in c if solve(s,m)]
   print(N,len(c),len(D[N]),max((max(s) for s in c),default=0),D[N][:10])
  print('mult',sorted([s for s in D[3] if any(p in D[2] for p in sub(s,2)) and any(p in D[1] for p in sub(s,1))],key=max)[:6])
  print('near',sorted(D[3],key=lambda s:sum(abs(n-m) for n in s))[:7])
