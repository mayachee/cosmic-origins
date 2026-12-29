import json, numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from reheating import c,m0,mp,R
def data(name):
    return np.loadtxt(name+'.csv',delimiter=',',skiprows=1)
Path("reheating-lab.html").write_text(Path("lab.template").read_text().replace("@DATA@",json.dumps(data("reheat").tolist())).replace("@FITS@",json.dumps(data("matched").tolist())))
navy,muted,teal,red,blue='#102e46','#496377','#00786d','#b8431b','#325bc2'
plt.rcParams.update({'font.size':12,'axes.labelcolor':navy,'xtick.color':muted,'ytick.color':muted,'text.color':navy,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c7d6de'})
fig=plt.figure(figsize=(12,7),facecolor='#f6fafb')
def title(x,y,t,size=12,col=navy,bold=False):
    fig.text(x,y,t,fontsize=size,color=col,weight='bold' if bold else 'normal')
title(.055,.932,'COSMIC ORIGINS     /     33                                         HYPOTHETICAL MODEL',12,teal,True)
title(.055,.845,'Can a shared source make the right amount of matter?',23,navy,True)
title(.055,.79,'Reheating supplies particles. The surviving charge sets a minimum dark matter density.',14,muted)
title(.055,.693,'1    A hot bath forms as the source decays',14,navy,True)
title(.533,.693,'2    Heavier particles carry more mass',14,navy,True)
a=fig.add_axes([.095,.311,.359,.33])
b=fig.add_axes([.58,.311,.369,.33])
for ax in [a,b]:
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#dbe6ea')
    ax.tick_params(length=0,pad=7)
u,_,_,s,d,f=data('history').T
a.semilogx(u,s,lw=3,color=teal,label='Entropy produced¹')
a.semilogx(u,f,lw=2.6,color=blue,ls='--',label='Radiation share²')
a.set(xlim=(.01,20),ylim=(0,1.05),xlabel='Time in parent lifetimes',xticks=[.01,.1,1,10],xticklabels=['0.01','0.1','1','10'],yticks=[0,.25,.5,.75,1],yticklabels=['0%','25%','50%','75%','100%'])
a.minorticks_off()
a.legend(frameon=False,loc='upper left',fontsize=11)
b.axvspan(0,c*m0,color='#e4f5f0')
b.axhline(R,ls='--',color=blue,lw=2)
for low,high,col in [(0,c*m0,teal),(c*m0,m0,red)]:
    x=np.array([low,high])
    b.plot(x,x/(mp*c),lw=3,color=col)
    b.scatter([high],[high/(mp*c)],s=72,color=col,zorder=4)
b.set(ylim=(0,17.2),xlim=(0,5.45),xticks=np.arange(6),yticks=[0,5.35714,10,15],yticklabels=['0','5.36','10','15'],xlabel='Dark particle mass (GeV)')
b.text(.15,15.4,'Minimum dark-to-baryon mass ratio',fontsize=11,color=muted)
b.text(3.89,13.0,'5.03 → 15.1',ha='right',weight='bold',color=red,fontsize=11)
b.text(1.53,7.0,'1.78',color=teal,weight='bold',ha='center')
b.text(5.2,3.74,'Observed ratio',color=blue,ha='right',fontsize=11)
title(.055,.164,'¹ Share of final thermal entropy in a fixed comoving volume.    ² Share of total energy in radiation.',11,muted)
title(.055,.091,'Equal initial dark and B − L charges   •   28/79 conversion into baryons   •   No later charge loss',13,teal,True)
title(.055,.04,'The 1.78 GeV ceiling follows from these assumptions. Additional pairs can only increase the dark density.',11.5,navy)
fig.savefig('reheating-test.png',dpi=168)
