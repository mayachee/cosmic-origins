from rank import *
from scipy.optimize import brentq
from math import prod,sqrt
def evaluate(m,n,lam):
    # m spheres on the low (or fluxless) branch. Others carry the first 4-m fluxes of (2,4,6).
    a=[(v/3)**2 for v in [2,4,6][:4-m]];b=(n/3)**2
    def xs(K):
        return [(1+sqrt(max(1-8*c*K,0)))/(4*c) for c in a]+[2*K/(1+sqrt(1-8*b*K))]*m
    def equation(K):
        return 4*K+sum(c*x*x for c,x in zip(a+[b]*m,xs(K)))-lam
    K=brentq(equation,0,.11/max(a),xtol=1.e-17)
    return K,1/prod(xs(K))
if __name__=='__main__':
    out=[]
    for n in [0,1]:
        for m in [1,2]:
            def diff(l):return evaluate(m,n,l)[1]-evaluate(m+1,n,l)[1]
            l=brentq(diff,.774,.781,xtol=1.e-15)
            k1,v1=evaluate(m,n,l);k2,v2=evaluate(m+1,n,l)
            print(n,m,l,k1,k2,v1,abs(v1-v2))
            for mm in [m,m+1]:
                k,v=evaluate(mm,n,l)
                h=1.e-7
                slope=(np.log(evaluate(mm,n,l+h)[1])-np.log(evaluate(mm,n,l-h)[1]))/(2*h)
                assert abs(k*slope+1)<1.e-6
            out.append(dict(low_flux=n,low_count=m,crossing_lambda=l,volume=v1,K_first=k1,K_second=k2,gap=abs(v1-v2)))
    save('crossings.csv',out)
