from arrows import *
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
navy='#132d43'
teal='#00766c'
orange='#b54b19'
muted='#476174'
fig=plt.figure(figsize=(11,8.15),facecolor='#f5f9fb')
def label(x,y,s,size=12,c=navy,b=False,align='left'):
    fig.text(x,y,s,fontsize=size,color=c,weight='bold' if b else 'normal',va='center',ha=align)
def chart(y,h):
    ax=fig.add_axes([.114,y,.808,h])
    for sp in ax.spines.values():sp.set_visible(False)
    ax.grid(axis='y',color='#dfebef')
    ax.tick_params(labelsize=11,length=0,pad=7,colors=muted)
    ax.set(xlim=(-32,32),xticks=range(-32,33,8))
    ax.axvline(0,color='#92a8b5',ls=':',lw=1.6)
    return ax
label(.055,.952,'COSMIC ORIGINS    /    29      •      REVERSIBLE MEMORY',11,teal,True)
label(.055,.888,'Can records pick a direction of time?',24,navy,True)
label(.055,.829,'The same reversible rule runs on both sides of time zero. Only the memory preparation changes.',12,muted)
label(.055,.748,'1   How often does the memory agree with the signal?',15,navy,True)
label(.055,.698,'At time zero, each pair of memory bits agrees 95% of the time. Each bit alone is random.',11.4,muted)
a=chart(.424,.223)
t=np.arange(-32,33)
earlier,later=np.array([read(i,.95) for i in t]).T
a.set(ylim=(.46,1.015),yticks=[.5,.65,.80,.95])
a.yaxis.set_major_formatter(PercentFormatter(1))
a.plot(t,np.maximum(earlier,later)*0+.5,c=muted,ls='--',lw=2)
for tt,vv,c in [(t[:33],later[:33],orange),(t[32:],earlier[32:],teal)]:
    a.plot(tt,vv,c=c,lw=3.5)
a.text(-20,.895,'Later signals',fontsize=12,weight='bold',color=orange)
a.text(6,.895,'Earlier signals',fontsize=12,weight='bold',color=teal)
a.text(-30,.551,'Chance  •  50%',fontsize=11,color=muted)
a.text(12,.551,'Equilibrium  •  50%',fontsize=11,color=muted)
label(.055,.342,'2   Where does the information come from?',15,navy,True)
label(.055,.298,'Each interaction moves information from agreement within a pair into a record of a signal.',11.4,muted)
a=chart(.116,.147)
info=1-entropy(.95)
a.fill_between(t,0,abs(t)*info,color='#b8e4df')
a.fill_between(t,abs(t)*info,64*info,color='#315369')
a.set_ylim(0,64*info)
a.set_yticks([0,32*info,64*info],['0 bits','22.8','45.7'])
a.text(0,29,'Order remaining in memory pairs',fontsize=11,color='white',weight='bold',ha='center')
for x in [-24,24]:a.text(x,4,'Records',fontsize=11,weight='bold',color=navy,ha='center')
label(.52,.046,'Time relative to the preparation  ·  steps',11.5,muted,False,'center')
fig.savefig('two-arrows.png',dpi=180)
