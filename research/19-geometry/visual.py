from geometry import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import json
data=json.loads((base/'frames.json').read_text())
navy='#122d45';teal='#00695f';rust='#a84313';gray='#4a6379';bg='#f8fbfc'
fig=plt.figure(figsize=(11.4,7.55),facecolor=bg)
def lab(x,y,s,z=12,c=navy,b=False,ha='left'):
    fig.text(x,y,s,fontsize=z,color=c,weight='bold' if b else 'normal',ha=ha,va='center')
lab(.055,.94,'COSMIC ORIGINS    /    19                                    QUANTUM GEOMETRY',11,teal,True)
lab(.055,.854,'One starting volume, two possible histories',24,navy,True)
lab(.055,.781,'Follow the clock from left to right. Darker bands show where the volume is more likely to be found.',13,gray)
ax=fig.add_axes([.112,.257,.546,.418],facecolor=bg)
m=Model()
x=m.x
vol=np.linspace(.40,1.65,850)
tt=np.linspace(-.70,.70,281)
dens=[];u=m.start
for j in range(141):
    if j:u=m.advance(u,5)
    vals=[np.interp(vol,x*x,abs(y)**2/m.dx/(2*x)) for y in u]
    dens.append(vals)
z=np.concatenate([dens[:0:-1],dens],axis=0).transpose(1,2,0)
white=np.array(mpl.colors.to_rgb(bg))
rgb=white[None,None,:]*np.ones((len(vol),len(tt),1))
for f,c in zip(z,[teal,rust]):
    rgb-=np.clip((f/2.5),0,1)[:,:,None]*(white-np.array(mpl.colors.to_rgb(c)))[None,None,:]
# jointly weight the two colors where the densities overlap
strength=(z.sum(axis=0)/2.6).clip(0,1)**.72
frac=z[0]/np.maximum(z.sum(axis=0),1.e-12)
mix=frac[:,:,None]*mpl.colors.to_rgb(teal)+(1-frac[:,:,None])*mpl.colors.to_rgb(rust)
rgb=strength[:,:,None]*mix+(1-strength[:,:,None])*white
ax.imshow(rgb,origin='lower',extent=[-.7025,.7025,.40,1.65],aspect='auto')
ax.axvline(0,color=navy,alpha=.46,ls='--',lw=1)
ax.set_xticks([-.7,-.35,0,.35,.7],['−0.70','−0.35','0','0.35','0.70'])
ax.set_yticks([.5,.75,1,1.25,1.5])
ax.set_ylabel('Volume relative to reference',color=gray,labelpad=10,size=12)
ax.set_xlabel('Dust clock reading in model units',color=gray,labelpad=10,size=12)
ax.spines[:].set_color('#b8cad6')
ax.tick_params(length=0,pad=7,labelsize=10,colors=gray)
lab(.695,.659,'At clock reading +0.70',13,navy,True)
for y,c,s,n in [(.581,teal,'Expanding component','1.298'),(.448,rust,'Contracting component','0.708'),(.315,navy,'Combined mean','1.003')]:
    lab(.696,y,s,12,c,True)
    lab(.696,y-.058,n,21,c,True)
lab(.055,.112,'The two matter components start with equal weight. Their average volume hides how far apart they move.',11.5,navy,True)
lab(.055,.054,'Closed, homogeneous model   •   Each value at right is a mean   •   Color intensity saturates in the densest regions',10.5,gray)
fig.savefig(base/'volume-histories.png',dpi=180)
if (base/'lab.template').exists():
    (base/'geometry-lab.html').write_text((base/'lab.template').read_text().replace('@DATA@',json.dumps(data,separators=(',',':'))))
