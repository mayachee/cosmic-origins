"""Integer enumeration plus checks on larger rings. No Monte Carlo used for quoted results."""
from arrows import *
from itertools import product
from collections import Counter
from random import Random
from fractions import Fraction
def inverse(s):
    # Reverse translations first, then the XOR, without using flip().
    a,x,y,v,w=s
    a,x,y=rotate(a,-v),list(rotate(x,-w)),rotate(y,-w)
    x[-1 if w==1 else 0]^=a[-1 if v==1 else 0]
    return a,tuple(x),y,v,w

def exhaustive(k):
    L=2*k
    counts=Counter()
    totals=Counter()
    num=0
    for bits in product((0,1),repeat=4*L):
        a,x,y=bits[:2*L],bits[2*L:3*L],bits[3*L:]
        agree=sum(i==j for i,j in zip(x,y))
        weight=19**agree # common denominator for p=19/20
        for v,w in product((-1,1),repeat=2):
            s=(a,x,y,v,w)
            num+=1
            assert inverse(s)==undo(s) and inverse(step(s))==s
            assert flip(flip(s))==s
            hits=observe(s,k)
            assert observe(flip(s),k)==hits[::-1]
            counts[hits]+=1
            for t,u in [(0,s)]+[(i,fn(s)) for i,fn in [(1,step),(-1,inverse)]]:
                for j in range(1,k+1 if t else 2):
                    if j>1:u=(step if t>0 else inverse)(u)
                    b,c=observe(u,k)
                    totals[t*j,0]+=weight*b
                    totals[t*j,1]+=weight*c
                    totals[t*j,2]+=weight
                    if t and j==k:
                        slots=[((-1 if w==1 else 0)-i*w)%L for i in (range(k) if t>0 else range(-k,0))]
                        assert (b if t>0 else c)==sum(x[i]==y[i] for i in slots)
    for b,c in product(range(k+1),repeat=2):
        assert counts[b,c]*4**k==num*comb(k,b)*comb(k,c)
    for t in range(-k,k+1):
        for j in [0,1]:
            actual=Fraction(totals[t,j],k*totals[t,2])
            expect=Fraction(1,2)+Fraction(9,20)*Fraction(max(0,t*(-1)**j),k)
            assert actual==expect
    print('PASS',num,'states. K =',k,'exact earlier and later scores, equilibrium law, reversal, crossing identity.')
def larger():
    rand=Random(2901)
    for L in [16,64,256]:
        for v,w in product((-1,1),repeat=2):
            bits=lambda n:tuple(rand.randrange(2) for i in range(n))
            s=(bits(2*L),bits(L),bits(L),v,w)
            a=s
            for j in range(4*L):
                assert undo(step(a))==a
                assert observe(a,L//2)==observe(flip(a),L//2)[::-1]
                a=step(a)
            assert a==s
    print('PASS larger rings, 12 full recurrence runs in all velocity sectors.')
if __name__=='__main__':
    exhaustive(1)
    exhaustive(2)
    larger()
