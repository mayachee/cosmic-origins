import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as p
from test49 import out,ceiling,target,T0,th,eval_model,g0,X0
import numpy as np
ink='#102840'
light='#456279'
blue='#147b80'
pink='#ad4565'
grey='#dbe5ea'
sand='#fbf9f3'
f=p.figure(figsize=(10,7.65),dpi=170,facecolor=sand)
def txt(x,y,text,size=12,color=ink,bold=False):
    f.text(x,y,text,ha='left',va='center',fontsize=size,color=color,fontweight='bold' if bold else 'normal')
txt(.065,.939,'COSMIC ORIGINS    /    49                                      MODEL TEST',11,blue,True)
txt(.062,.861,'Can a random fluctuation explain the excess?',20,ink,True)
txt(.065,.755,'1   Which sign wins?',16,ink,True)
txt(.065,.70,'8,192 simulated regions with no preferred direction',12,light)
a=f.add_axes([.065,.547,.87,.106])
lo,hi=np.loadtxt(out/'base.csv',skiprows=1,delimiter=',',usecols=[0,1]).T
n1=(lo>0).sum()
n3=(hi<0).sum()
x=0
for n,name,c,tc in [(n1,'Matter sign',blue,'white'),(len(lo)-n1-n3,'Mixed signs',grey,ink),(n3,'Antimatter sign',pink,'white')]:
    a.barh(0,n,left=x,color=c,height=1)
    a.text(x+n/2,0,f'{n:,}   /   {n/len(lo):.1%}\n{name}',color=tc,ha='center',va='center',fontsize=12,fontweight='bold')
    x+=n
a.set_xlim(0,x)
a.axis('off')
txt(.065,.504,'Reversing every fluctuation swaps the two outer groups. Both signs are equally likely.',11,light)
txt(.065,.409,'2   How much matter can survive?',16,ink,True)
txt(.065,.352,'Best case at the original reheating scale, assuming no loss of the excess',12,light)
a=f.add_axes([.065,.145,.87,.155],facecolor=sand)
a.set_xlim(-.59,1.16)
a.set_ylim(-.5,1.5)
for i,name,r,col in [(1,'Observed target',1,ink),(0,'Model upper bound',ceiling(.12,T0)/target,blue)]:
    a.text(-.59,i,name,fontsize=12,color=ink,va='center',fontweight='bold')
    a.barh(i,1,color=grey,height=.49)
    a.barh(i,r,color=col,height=.49)
    a.text(r+.025,i,f'{100*r:.1f}%',va='center',color=col,fontsize=12,fontweight='bold')
a.axis('off')
txt(.065,.09,'The bound assumes the simplest neutrino interpretation and uses 0.12 eV as a generous limit.',10.5,light)
txt(.065,.05,'The sign counts describe field simulations. The amount is a separate calculation from particle decays.',10.5,light)
f.savefig(out/'matter-test.png')
