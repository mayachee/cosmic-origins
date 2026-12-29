from hydrogen import *
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
from pathlib import Path
navy='#132d43'
teal='#00766c'
orange='#b94b1a'
muted='#476174'
f=plt.figure(figsize=(11,8.5),facecolor='#f5f9fb')
def label(x,y,s,size=12,c=navy,b=False):
    f.text(x,y,s,fontsize=size,color=c,weight='bold' if b else 'normal',va='center')
def ax(y,h):
    a=f.add_axes([.11,y,.82,h])
    a.tick_params(length=0,pad=7,colors=muted,labelsize=11)
    for s in a.spines.values():s.set_visible(False)
    a.grid(axis='y',color='#dae6ec')
    return a
label(.055,.954,'COSMIC ORIGINS    /    28      •      NEUTRAL HYDROGEN',11,teal,True)
label(.055,.897,'How long can hydrogen remember light?',24,navy,True)
label(.055,.845,'Two model experiments at redshift 50, with radiation alone changing the atomic spins.',12,muted)
n,tau,D=model()
half=tau*np.log(2)
label(.055,.78,'1    After the light becomes uniform',15,navy,True)
label(.62,.78,'Fraction of initial alignment',11,muted)
a=ax(.55,.19)
x=np.linspace(0,20,400)
a.plot(x,np.exp(-1000*x/tau),color=teal,lw=3)
a.set(xlim=(0,20),ylim=(-.025,1.04),xticks=range(0,21,5),yticks=[0,.25,.50,.75,1])
a.yaxis.set_major_formatter(PercentFormatter(1))
a.vlines(half/1000,0,.5,color=teal,ls=':')
a.scatter(half/1000,.5,color=teal,s=60,zorder=5)
a.text(4.3,.54,'Half remains after 3,770 years',fontsize=12,color=teal,weight='bold')
a.set_xlabel('Thousands of years since the directional pattern disappeared',fontsize=11,labelpad=7,color=muted)
label(.055,.425,'2    Under continuously changing light',15,navy,True)
label(.62,.425,'Spin imbalance per billion atoms',11,muted)
a=ax(.18,.20)
p,g=curve(1000*x,tau,10000)
a.plot(x,D*1e9*p,lw=3,color=teal)
a.plot(x,D*1e9*g,lw=3,color=orange,ls='--')
a.set(xlim=(0,20),ylim=(0,.41),xticks=range(0,21,5),yticks=[0,.1,.2,.3,.4])
a.axvline(5,color='#8ba1b2',ls=':')
for c,v,txt in [(teal,p,'Earlier light'),(orange,g,'Later light')]:
    xx=curve(5000,tau,10000)[int(c==orange)]*D*1e9
    a.scatter(5,xx,s=65,color=c,edgecolor='white',zorder=5)
    a.text(5.5,xx+.006,txt+'   %.3f'%xx,color=c,fontsize=11.3,weight='bold')
a.set_xlabel('Thousands of years before or after the spin reading',fontsize=11,labelpad=7,color=muted)
label(.055,.068,'The second test assumes a changing pattern with a 10,000-year correlation time and amplitude 0.00001.',10.7,muted)
label(.055,.039,'The imbalance is an ensemble average conditioned on the light pattern. These curves are model predictions.',10.7,muted)
f.savefig('hydrogen-memory.png',dpi=180)
