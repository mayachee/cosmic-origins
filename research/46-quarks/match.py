"""Step 46. Natural units with energies in GeV. Quark CP and two candidate interactions."""
import numpy as np
import csv
from math import sin,cos,pi,erf,sqrt
from domains import F,H,power,alpha,out
# SM MS-bar central input values, arXiv:2510.01312 Table 2 (PDG 2024 input).
# mu, u,c,t,d,s,b,theta12,theta23,theta13,delta,J_table.
rows=np.array([
[1e3,6.15e-6,3.11e-3,.8616,1.35e-5,2.68e-4,.01401,.22704,.04275,.00377,1.139,3.23e-5],
[1e7,4.39e-6,2.22e-3,.6462,.97e-5,1.93e-4,.00961,.22706,.04486,.00396,1.139,3.56e-5],
[1e9,3.90e-6,1.98e-3,.5838,.87e-5,1.72e-4,.00844,.22706,.04560,.00403,1.139,3.68e-5],
[1e12,3.37e-6,1.71e-3,.5138,.75e-5,1.50e-4,.00719,.22707,.04650,.00411,1.139,3.83e-5],
[1e16,2.87e-6,1.45e-3,.4454,.65e-5,1.29e-4,.00606,.22708,.04743,.00419,1.139,3.98e-5]])
def Jangle(row):
    x,y,z,d=row[7:11]
    return sin(x)*cos(x)*sin(y)*cos(y)*sin(z)*cos(z)**2*sin(d)
def diff(t):
    a,b,c=t**2
    return (c-b)*(c-a)*(b-a)
def invariant(row):
    return Jangle(row)*diff(row[1:4])*diff(row[4:7])
sigma=power()[2]
unit=sigma*alpha*(2*alpha+3)/(12*F)
R=12*H*H
fields={k:np.loadtxt(out/(k+'-extrema.csv'),delimiter=',',skiprows=1) for k in ['base','delay1','delay2']}
threshold=np.quantile(-fields['base'][:,0],.95)*unit
def signs(key,xi):
    v=fields[key]
    p=(v[:,0]+xi/unit>0).sum()
    n=(v[:,1]+xi/unit<0).sum()
    return p,n,len(v)-p-n
benchmark=rows[3]
I=invariant(benchmark)
M=benchmark[0]
# Curvature interaction -C_R I F^2 R sin(theta)
# Separate potential interaction -C_V I M^4 sin(theta).
flat=I*M**4/(F**2*R)
if __name__=='__main__':
    print('H, R, F, xi per sigma, ξ95 early',H,R,F,unit,threshold)
    with (out/'scales.csv').open('w',newline='') as fp:
        w=csv.writer(fp)
        w.writerow(['mu_GeV','J_reconstructed','J_table','up_product','down_product','I','C_R_for_95','C_V_for_95_if_mass_equals_mu','xi_equivalent_for_unit_C_V'])
        for r in rows:
            i=invariant(r)
            eq=i*r[0]**4/(F**2*R)
            vals=[r[0],Jangle(r),r[-1],diff(r[1:4]),diff(r[4:7]),i,threshold/i,threshold/eq,eq]
            print('Scale row',*vals)
            w.writerow(vals)
    print('Benchmark I, ratio to 1e-17, shift in sigma, mean signed fraction',I,I/1e-17,I/unit,erf(I/unit/sqrt(2)))
    print('Unit potential ξ equivalent, coefficient for 95%, coefficient for 1e-17',flat,threshold/flat,1e-17/flat)
    print('Potential amplitude at C_V=1 and at threshold (GeV^4)',I*M**4,threshold*R*F**2)
    with (out/'responses.csv').open('w',newline='') as fp:
        w=csv.writer(fp)
        w.writerow(['start','interaction','coefficient','equivalent_xi','shift_sigma','positive','negative','mixed','total','mean_signed_fraction'])
        for key,v in fields.items():
            t=np.quantile(-v[:,0],.95)*unit
            print('Timing, threshold, C_V needed',key,t,t/flat)
            for model,eq,cs in [('curvature',I,[-1,0,1,t/I]),('potential',flat,[-1,-.1,-.01,0,.01,.1,1,t/flat])]:
                for c in cs:
                    xi=c*eq
                    line=[key,model,c,xi,xi/unit,*signs(key,xi),len(v),erf(xi/unit/sqrt(2))]
                    if key=='base':print(*line)
                    w.writerow(line)
