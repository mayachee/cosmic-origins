"""Exact integer interval check for attenuation that waits for a doubling."""
from math import comb
from fractions import Fraction
def cdf(n,r,f,den):
    # Count numerator for at most r successes, failure probability f/den.
    return sum(comb(n,j)*(den-f)**j*f**(n-j) for j in range(r+1))
def bound(k=25,m=24,steps=10000):
    # t = exp[-a/(3k)], fast failure t^k, slow failure t^(2m).
    # Complementary CDFs are decreasing in t, so opposite endpoints bound the gap.
    D=steps**k
    L=steps**(2*m)
    align=steps**(18*(k-m))
    worst=-1
    for i in range(steps):
        u=cdf(9,3,(i+1)**(2*m),L)*align-cdf(18,2,i**k,D)
        if u>worst: worst=u;location=i
    return Fraction(worst,D**18),location
if __name__=='__main__':
    # exp(2m/k) > (k/(k-m))^2 / 2^7 proves the growth inequality without logs.
    x=Fraction(48,25)
    assert 1+x+x**2/2+x**3/6 > Fraction(625,128)
    b,i=bound()
    print('Upper bound, rounded UP to 6 decimal places:',-(-b*10**6//1)/10**6,'grid cell',i)
