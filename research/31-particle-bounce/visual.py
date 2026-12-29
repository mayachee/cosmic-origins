from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
import json
navy='#112c42'
teal='#00776d'
rust='#b54b1a'
muted='#496277'
grey='#dae4eb'
data=np.loadtxt('scan.csv',skiprows=1,delimiter=',')
ref=data[(data[:,0]==1)&(data[:,1]==4)][0]
fig=plt.figure(figsize=(11,7.6),facecolor='#f5f9fb')
def label(x,y,s,size=12,c=navy,b=False,align='left'):
    fig.text(x,y,s,fontsize=size,color=c,weight='bold' if b else 'normal',va='center',ha=align)
def graph(x,y,w,h):
    a=fig.add_axes([x,y,w,h])
    for sp in a.spines.values():sp.set_visible(False)
    a.tick_params(length=0,pad=6,colors=muted,labelsize=11)
    a.grid(axis='y',color=grey)
    return a
label(.055,.95,'COSMIC ORIGINS    /    31     •     QUANTUM PARTICLE PRODUCTION',11,teal,True)
label(.055,.88,'One interaction can bias two particle families',22,navy,True)
label(.055,.82,'The same bounce gives opposite results when we reverse the direction of the phase rotation.',12,muted)
label(.055,.74,'1    The universe reaches a minimum size',13,navy,True)
label(.545,.74,'2    The excess follows the phase',13,navy,True)
a=graph(.094,.421,.35,.255)
t=np.linspace(-4,4,300)
a.set(xlim=(-4,4),ylim=(.9,2.35),xticks=[-4,-2,0,2,4],yticks=[1,1.5,2])
a.fill_between(t,.90, .9+1.44*np.exp(-.5*(t/.8)**2),color='#e7f4f2')
a.plot(t,np.sqrt(1+.25*t*t),color=teal,lw=3.2)
a.text(0,2.1,'Interaction',ha='center',color=teal,fontsize=10)
a.text(0,1.91,'strongest here',ha='center',color=teal,fontsize=10)
a.scatter([0],[1],color=teal,s=55,edgecolor='white',zorder=5)
a.set_xlabel('Conformal time',color=muted,labelpad=7,fontsize=11)
a=graph(.59,.421,.35,.255)
a.set(xlim=(-1.6,1.6),ylim=(-.84,.84),xticks=[-1,0,1],xticklabels=['Reverse','Fixed','Forward'],yticks=[-.6,0,.6])
v=data[(data[:,0]==1)&np.isin(data[:,1],[-4,0,4]),6]
a.axhline(0,color='#8ca9b6',lw=1)
a.bar([-1,0,1],v,color=[rust,navy,teal],width=.56,zorder=3)
for i,u in enumerate(v):a.text(i-1,u+(.06 if u>=0 else -.06),('0' if i==1 else f'{u:+.3f}'),fontsize=11,color=navy,ha='center',va='bottom' if u>=0 else 'top',weight='bold')
a.set_xlabel('Phase rotation of the coupling',color=muted,labelpad=7,fontsize=11)
label(.055,.325,'Radius in multiples of its minimum value',10.6,muted)
label(.545,.325,'Mean particles minus antiparticles in each family',10.6,muted)
label(.055,.242,'3    What would one measurement find in the forward example?',14,navy,True)
a=fig.add_axes([.055,.122,.89,.08])
a.set_xlim(0,1);a.set_ylim(0,1);a.axis('off')
w=ref[13]
a.axvspan(0,w,color='#d8e4ed')
a.axvspan(w,1,color=teal)
a.text(w/2,.5,'56.95%   •   Zero net excess',color=navy,weight='bold',ha='center',va='center',fontsize=12)
a.text((1+w)/2,.5,'43.05%   •   Positive excess',color='white',weight='bold',ha='center',va='center',fontsize=12)
label(.055,.068,'Negative outcomes are below the displayed precision. These are probabilities in a simplified model of two hypothetical fields.',10.2,muted)
fig.savefig('shared-production.png',dpi=180)
def lab():
    Path('particle-lab.html').write_text(Path('lab.template').read_text().replace('@DATA@',json.dumps(data.tolist(),separators=(',',':'))))
if Path('lab.template').exists():lab()
