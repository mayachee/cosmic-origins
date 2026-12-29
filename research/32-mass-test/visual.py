from mass import *
from pathlib import Path
import json
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator
navy='#112c42'
teal='#00776d'
rust='#af4718'
muted='#496277'
grey='#dbe7ec'
fig=plt.figure(figsize=(11.6,8),facecolor='#f5f9fb')
def label(x,y,s,size=12,c=navy,b=False,align='left'):
    fig.text(x,y,s,fontsize=size,color=c,weight='bold' if b else 'normal',va='center',ha=align)
label(.052,.952,'COSMIC ORIGINS    /    32      •      DARK MATTER MASS TEST',11,teal,True)
label(.052,.884,'Matching the mass still leaves too few particles',22,navy,True)
label(.052,.829,'Assume one stable dark particle survives per baryon. Change only the physical scale of the Step 31 bounce.',11.5,muted)
label(.052,.747,'1    The mass changes by a factor of almost a quadrillion',14,navy,True)
label(.052,.684,'4.87 × 10¹⁵ GeV',18,rust,True)
label(.052,.643,'Original mass from the chosen bounce radius',10.8,muted)
label(.55,.684,'5.03 GeV',18,teal,True)
label(.55,.643,'Target inferred from the observed density ratio',10.8,muted)
label(.052,.558,'2    How many particles could the rescaled bounce supply?',14,navy,True)
a=fig.add_axes([.075,.253,.84,.214])
a.set_xlim(-2,81);a.set_ylim(-.55,2.6)
for sp in a.spines.values():sp.set_visible(False)
a.tick_params(length=0,pad=6,colors=muted,labelsize=11)
a.set_xticks([0,20,40,60,80],['1','10²⁰','10⁴⁰','10⁶⁰','10⁸⁰'])
a.set_yticks([])
a.grid(axis='x',color=grey)
for j,v,c,txt in [(2,.61380942,rust,'Mean excess in the model'),(1,budget(2*M/target),rust,'Maximum from all available energy'),(0,NB,teal,'Baryons in one Hubble sphere today')]:
    x=np.log10(v)
    a.plot([-1,x],[j,j],color=c,lw=4,solid_capstyle='round',zorder=2)
    a.scatter(x,j,color=c,s=75,zorder=3)
    a.text(x+(1.4 if j else -1.4),j+(.27 if not j else 0),['2.72 × 10⁷⁸','1.43 × 10³⁸','0.614'][j]+'   '+txt,va='center',ha='left' if j else 'right',fontsize=11.6,color=navy,weight='bold')
label(.49,.18,'Particle count  ·  logarithmic scale',11,muted,False,'center')
label(.052,.113,'Even the upper bound falls short by a factor of 1.9 × 10⁴⁰.',15,navy,True)
label(.052,.057,'The bound uses the entire closed model at η = 10, fixed particle masses, positive energy and no later production.',10.8,muted)
fig.savefig('mass-and-number.png',dpi=180)
if Path('lab.template').exists():
    arr=np.loadtxt('freeze-in.csv',delimiter=',',skiprows=1)
    Path('mass-lab.html').write_text(Path('lab.template').read_text().replace('@FIT@',json.dumps(arr.tolist(),separators=(',',':'))))
