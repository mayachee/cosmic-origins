from relic import *
TO_CGS=.38937937e-27*2.99792458e10
LIMIT=3.2e-28
def diagnostic(m,mid=.17):
    rate=rate_for(m,mid)
    m,_,net,anti,pair,ratio=freeze(m,rate,mid=mid)
    p=2*anti*(net+anti)/(net+2*anti)**2*rate*TO_CGS/m
    return [m,mid,rate,rate*TO_CGS,net,anti,pair,ratio,p,LIMIT/p]
if __name__=='__main__':
    with open('matched.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['mass_GeV','crossover_GeV','rate_GeV_m2','rate_cm3_s','net_yield','anti_yield','symmetric_fraction','density_ratio','pann_if_feff_1','feff_ceiling'])
        for m in [1.,1.5,1.7,1.75,1.76,1.77,1.775,1.78,1.781]:
            for mid in [.14,.17,.20]:
                row=diagnostic(m,mid)
                w.writerow(row)
                if mid==.17:print('mass, cm3/s, pair frac, ratio, p at f=.3, max f:',m,row[3],row[6],row[7],row[8]*.3,row[9],flush=True)
