import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
from pathlib import Path
from clock import count
ROOT=Path(__file__).resolve().parent
rows=count(200)
ink='#162e46'
muted='#425e75'
teal='#00756a'
gold='#ac450b'
light='#d3dfe6'
fig=plt.figure(figsize=(10,7.1),dpi=170)
def caption(x,y,msg,size=12,col=ink,weight='normal',ha='left'):
    fig.text(x,y,msg,fontsize=size,color=col,weight=weight,ha=ha)
caption(.047,.932,'COSMIC ORIGINS     /     A FINITE QUANTUM MODEL',11,teal,'bold')
caption(.047,.855,'Can a stationary state contain motion?',23,ink,'bold')
caption(.047,.795,'Each clock reading selects a different position in the same quantum state.',13,muted)
for t in range(6):
    ax=fig.add_axes([.039+t*.154,.535,.145,.192],aspect='equal')
    a=np.arange(6)*np.pi/3
    x,y=np.sin(a),np.cos(a)
    ax.plot(np.r_[x,0],np.r_[y,1],color='#9cb1c1',lw=2.2,zorder=0)
    indices=np.arange(t+1) if t<=3 else np.arange(0,t-7,-1)
    ax.plot(x[indices],y[indices],lw=3.5,color=teal,zorder=1)
    for i in range(6):
        ax.add_patch(Circle((x[i],y[i]),.167,facecolor=gold if i==t else (ink if i==0 else 'white'),edgecolor=gold if i==t else (ink if i==0 else '#849daf'),lw=1.4))
    ax.text(0,1,'A',color='white',ha='center',va='center',fontsize=9,weight='bold')
    ax.set(xlim=(-1.2,1.2),ylim=(-1.36,1.36))
    ax.axis('off')
    caption(.1115+t*.154,.733,f'Clock {t}',11,ink,'bold','center')
    d=min(t,6-t)
    caption(.1115+t*.154,.509,str(d)+(' link' if d==1 else ' links'),12,teal,'bold','center')
caption(.047,.452,'A marks the starting point. The orange dot marks the walker. Green shows a shortest route back to A.',10.5,muted)
fig.add_artist(plt.Line2D([.047,.955],[.414,.414],color=light))
caption(.047,.351,'Do the same rules keep a larger space connected?',16,ink,'bold')
ax=fig.add_axes([.09,.125,.47,.17])
n,p=zip(*[(r[0],r[-1]*100) for r in rows if r[0]>=6])
ax.plot(n,p,lw=2.6,color=teal)
ax.set(xticks=[6,50,100,150,200],yticks=[0,50,100],yticklabels=['0%','50%','100%'],ylim=(0,104),xlim=(5,200))
ax.grid(axis='y',color=light)
ax.spines[:].set_visible(False)
ax.tick_params(length=0,pad=5,colors=muted)
ax.set_xlabel('Number of points',color=muted,labelpad=5)
caption(.624,.262,'100% at 6 points',13,ink,'bold')
caption(.624,.199,'15.7% at 200 points',13,gold,'bold')
caption(.624,.13,'Share of allowed graphs forming',10.5,muted)
caption(.624,.097,'a single ring, with equal weights.',10.5,muted)
caption(.047,.025,'The ring is one possible labeling. Links are units of graph distance. No physical lengths or seconds are assumed.',9.3,muted)
fig.savefig(ROOT/'clock-and-distance.png')
