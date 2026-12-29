from cap import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import json
data=np.genfromtxt(root/'smooth-traces.csv',delimiter=',',names=True)
ink='#142e45';gray='#456177';teal='#00786d';orange='#b54518';pale='#d4e0e9'
fig=plt.figure(figsize=(9,6.6),dpi=170,facecolor='#fbfcfe')
def label(x,y,s,size=11,c=ink,bold=False):
    fig.text(x,y,s,fontsize=size,color=c,weight='bold' if bold else 'normal')
label(.05,.94,'COSMIC ORIGINS     /     12                                       FROM REST TO EXPANSION',9.5,teal,True)
label(.05,.854,'What lets two more directions grow?',20,ink,True)
label(.05,.795,'The circle grows in the unmodified solution. One sphere must expand to add two directions.',10.7,gray)
label(.05,.749,'The lines follow that sphere from rest under three assumptions about extra energy.',10.7,gray)
ax=fig.add_axes([.11,.307,.558,.352],facecolor='none')
ax.set_yscale('log');ax.set_ylim(1,180);ax.set_xlim(0,120)
ax.set_xticks([0,20,40,60,80,100,120])
ax.set_yticks([1,3,10,30,100],['1','3','10','30','100'])
ax.minorticks_off();ax.tick_params(length=0,pad=6,labelsize=10,colors=gray)
for sp in ax.spines.values():sp.set_visible(False)
ax.grid(color=pale,lw=.85);ax.set_xlabel('Model time',color=gray,labelpad=8)
ax.set_ylabel('Sphere radius',color=gray,labelpad=4)
for c,color in [(-.0001,teal),(.0001,orange)]:
    d=data[data['C']==c];ax.plot(d['t'],d['R4'],color=color,lw=3)
    if c>0:
        ax.scatter(d['t'][-1],d['R4'][-1],s=35,c=color,zorder=5)
        ax.plot([d['t'][-1],120],[d['R4'][-1]]*2,c=color,lw=1,ls=':')
ax.axhline(1/np.sqrt(x0[3]),ls='--',lw=1.5,c=ink)
for yy,t1,t2,c in [(.609,'Negative term','3 directions grow',teal),(.47,'No extra term','Only the circle grows',ink),(.354,'Positive term','Rapid contraction',orange)]:
 label(.706,yy,t1,11.5,c,True);label(.706,yy-.038,t2,10,gray)
label(.05,.158,'The sign of the added term changes the outcome.',13,ink,True)
label(.05,.104,'This energy source is hypothetical. Its sign and strength were chosen for a test. The dotted line',10,gray)
label(.05,.066,'marks the stopping radius for contraction. The vertical scale is logarithmic and uses model units.',10,gray)
fig.savefig(root/'starting-from-rest.png')
def record(d,keys):
 return [[float(f'{r[key]:.8g}') for key in keys] for r in d[::2]]
def pack(d,k1,k2):
 return {str(t):record(d[d[k1]==t],['t',k2,'R1','R2','R3','R4','P','theta']) for t in sorted(set(d[k1]))}
modes=np.genfromtxt(root/'traces.csv',delimiter=',',names=True)
payload=[pack(data,'C','A'),pack(modes,'eps','flat'),k,(x0**-.5).tolist()]
(root/'boundary-lab.html').write_text((root/'lab.template').read_text().replace('__DATA__',json.dumps(payload,separators=(',',':'))))
