"""Two-sector toy calculation. Use Python 3, NumPy and Matplotlib."""
from math import pi, sqrt, sin, isclose, asin, degrees
import numpy as np
import matplotlib.pyplot as plt
import csv
# Step 33 reference inputs, for an illustrative fixed yield and no erasure.
yield_N=7.043986377677955e-7
target_B=8.698176765131204e-11
conversion=28/79
target=target_B/(conversion*yield_N)
ratio=0.10 # M1/M2
M1=1e12
width=1.418222219462835e-6
a=sqrt(8*pi*width/M1)
def source(y1,d1,y2,d2,p,q):
    # Magnitudes y, d, phases p and q. Eqs. 2.3 and 2.4, arXiv:1101.4936.
    K=ratio/(16*pi*(y1*y1+d1*d1))
    cross=y1*d1*y2*d2*sin(p+q)
    return K*(2*(y1*y2)**2*sin(2*p)+cross),K*(2*(d1*d2)**2*sin(2*q)+cross)
def equal(g,theta):
    return 3/(32*pi)*ratio*g*g*np.sin(2*theta)
fit=sqrt(target*32*pi/(3*ratio))
print('Required absolute source per sector',target)
print('Illustrative common N1 coupling from the Step 33 width',a)
print('Minimum g at maximal phase',fit)
print('Angle for g=0.4 in degrees, positive magnitude branch',degrees(asin(target/equal(.4,pi/4)))/2)
print('g, largest source magnitude, fraction of target, maximum YB magnitude')
angles=np.linspace(-pi/2,pi/2,361)
with open('phase-scan.csv','w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['g','angle_deg','epsilon_lepton','epsilon_dark','abs_net_baryon_yield','fraction_of_target'])
    for g in [.1,.2,fit,.4]:
        top=equal(g,pi/4)
        print(g,top,top/target,top*conversion*yield_N)
        for theta in angles:
            l,d=source(a,a,g,g,theta,theta)
            assert isclose(l,d,abs_tol=1e-18)
            assert isclose(l,equal(g,theta),abs_tol=1e-18)
            assert isclose(l,-equal(g,-theta),abs_tol=1e-18)
            assert isclose(source(2*a,2*a,g,g,theta,theta)[0],l,abs_tol=1e-18)
            w.writerow([g,degrees(theta),l,d,abs(l)*conversion*yield_N,abs(l)/target])
assert isclose(equal(fit,pi/4),target)
assert isclose(equal(.4,pi/4)/equal(.2,pi/4),4)
print('PASS. 1444 phase points, equal sources, CP reversal, N1 common scale cancellation and g-squared scaling.')
navy='#0A1526';white='#FAFCFF';muted='#C2D0DF';teal='#46E5DC';gold='#FFC46F';pink='#FE9AB0'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':14,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#48617B','xtick.color':muted,'ytick.color':muted,'axes.labelcolor':muted,'text.color':white})
fig=plt.figure(figsize=(9,8.1),facecolor=navy)
def title(y,t,size,col=white,bold=False):
    fig.text(.065,y,t,color=col,fontsize=size,weight='bold' if bold else 'normal')
title(.93,'COSMIC ORIGINS     /     35      •      TWO-SECTOR MODEL',13,teal,True)
title(.852,'One symmetry, different amounts',27,white,True)
title(.788,'Both curves give equal visible and dark excesses at the source.',15,muted)
title(.746,'Only the interaction strength g changes between them.',15,muted)
ax=fig.add_axes([.12,.274,.80,.41],facecolor=navy)
x=np.linspace(0,90,361)
ax.set(xlim=(0,90),ylim=(0,155),xticks=[0,15,30,45,60,75,90],yticks=[0,50,100,150],yticklabels=['0%','50%','100%','150%'])
ax.tick_params(length=0,pad=9)
ax.grid(axis='y',color='#273B50')
ax.axhline(100,color=white,ls='--',lw=1.7)
ax.axvline(45,color='#597188',ls=':',lw=1.5)
for g,col in [(.4,teal),(.2,gold)]:
    y=100*equal(g,np.deg2rad(x))/target
    ax.plot(x,y,color=col,lw=3.7)
    ax.scatter(45,max(y),color=col,s=70,zorder=4)
    ax.text(45,max(y)+5,f'g = {g:.2f}     {max(y):.1f}%',color=col,ha='center',va='bottom',weight='bold',fontsize=13)
ax.text(1,105,'Required bias',color=white,fontsize=13)
ax.set_xlabel('CP phase in degrees',labelpad=12)
title(.118,'At 45°, doubling g multiplies the bias by four.',18,white,True)
title(.058,'Illustrative masses M₂ = 10 M₁. The target assumes no later erasure.',13,muted)
fig.savefig('symmetry-test.png',dpi=170)
