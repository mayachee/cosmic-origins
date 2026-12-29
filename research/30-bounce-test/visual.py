import numpy as np
from bounce import *
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
navy='#132d43'
teal='#00766c'
orange='#b54b19'
muted='#476174'
fig=plt.figure(figsize=(11.5,8.1),facecolor='#f5f9fb')
def label(x,y,s,size=12,c=navy,b=False,align='left'):
    fig.text(x,y,s,fontsize=size,color=c,weight='bold' if b else 'normal',va='center',ha=align)
def chart(x,y,w,h):
    ax=fig.add_axes([x,y,w,h])
    for sp in ax.spines.values():sp.set_visible(False)
    ax.grid(axis='y',color='#dfebef')
    ax.tick_params(labelsize=10.7,length=0,pad=6,colors=muted)
    return ax
label(.052,.952,'COSMIC ORIGINS    /    30      •      TESTS OF A GRAVITATIONAL BOUNCE',11,teal,True)
label(.052,.89,'Does a bounce explain the arrow of time?',24,navy,True)
label(.052,.837,'Two exact counterexamples separate the size of a system from its internal state.',12,muted)
label(.053,.765,'1    Three gravitating masses',14,navy,True)
label(.55,.765,'2    A closed universe with radiation',14,navy,True)
d=np.loadtxt('three-body.csv',delimiter=',',skiprows=1)
t=d[:,0]
a=chart(.10,.46,.35,.253)
a.axvline(0,color='#93a9b5',ls=':',lw=1.5)
a.plot(t,d[:,1]/d[200,1],c=teal,lw=3)
a.plot(t,d[:,2]/d[200,2],c=orange,lw=2.8,ls='--')
a.set(xlim=(-.24,.24),xticks=[-.2,-.1,0,.1,.2],ylim=(.988,1.068),yticks=[1,1.02,1.04,1.06])
a.yaxis.set_major_formatter(PercentFormatter(1))
i=d[:,2].argmin()
a.scatter([0,t[i]],[1,d[i,2]/d[200,2]],s=53,color=[teal,orange],edgecolor='white',zorder=5)
a.text(-.108,1.045,'Clustering',fontsize=11,color=orange,weight='bold')
a.text(.147,1.021,'Size',fontsize=11,color=teal,weight='bold')
a.set_xlabel('Time in model units',color=muted,labelpad=7,fontsize=11)
a=chart(.59,.46,.355,.253)
u=np.linspace(-1.5,1.5,451)
a.set(xlim=(-1.5,1.5),xticks=[-1.5,-.75,0,.75,1.5],ylim=(.9,2.2),yticks=[1,1.5,2])
a.yaxis.set_major_formatter(PercentFormatter(1))
a.axvline(0,color='#93a9b5',ls=':',lw=1.5)
a.plot(u,np.sqrt((1+.6*np.cosh(2*u))/1.6),c=teal,lw=3)
a.axhline(1,color=orange,lw=2.8,ls='--')
a.text(-.65,1.86,'Cosmic size',fontsize=11,color=teal,weight='bold')
a.text(0,1.43,'Photon entropy\nstays constant',ha='center',fontsize=11,color=orange,weight='bold')
a.set_xlabel('Time in vacuum expansion units',color=muted,labelpad=7,fontsize=11)
label(.052,.354,'Each quantity equals 100% at time zero. Dots on the left mark the two different minima.',11,muted)
label(.052,.282,'3    What could fit at a hypothetical early bounce?',15,navy,True)
label(.052,.23,'Assume a radius 1/10,000 of today’s, positive spatial curvature K = 0.001 and ordinary general relativity.',11.3,muted)
label(.052,.158,'< 0.212 parts per million',17,teal,True)
label(.55,.158,'< 5.28 parts per million',17,teal,True)
label(.052,.11,'of today’s matter in the same comoving region',10.7,navy)
label(.55,.11,'of today’s thermal photon entropy in that region',10.7,navy)
label(.052,.045,'Separate upper limits under the energy assumptions in the notes. These are model constraints, not measured fractions.',10.3,muted)
fig.savefig('gravity-and-time.png',dpi=180)
