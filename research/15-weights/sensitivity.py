from history import *
from fractions import Fraction
def vary(j):
    cat=catalogue(Fraction(j,1000))
    out=[]
    for label,group in [('inclusive',cat),('positive',[r for r in cat if not r['flux'].startswith('0 ')])]:
        for sign,r in [('+',group[0]),('-',group[-1])]:
            row=evolve(r,lam=j/1000)
            out.append(dict(cosmological_constant=j/1000,flux_rule=label,sign=sign,count=len(group),**r,**row))
    return out
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=5) as pool:
        rows=[]
        for rr in pool.map(vary,range(770,781)):
            rows.extend(rr)
            print(rr[0]['cosmological_constant'],[(r['flux'],r['outcome']) for r in rr],flush=True)
    save('sensitivity.csv',rows)
