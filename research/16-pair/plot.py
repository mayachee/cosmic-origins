from field import root
from pair import delta
import csv,json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Ellipse
def rows(file):
    with open(root/(file+'.csv')) as f:return list(csv.DictReader(f))
colors=['#006d63','#9e491c','#4c5c78']
bg='#f5f8fc';ink='#152f47';muted='#415d72'
fig=plt.figure(figsize=(11.5,7.55),facecolor=bg)
def txt(x,y,t,size=13,c=ink,b=False,align='center'):
 fig.text(x,y,t,fontsize=size,color=c,fontweight='bold' if b else 'normal',ha=align,va='center')
txt(.045,.944,'COSMIC ORIGINS    /    16                               TWO COUPLED QUANTUM OSCILLATORS',11,colors[0],True,'left')
txt(.045,.864,'One stationary state, two opposite correlations',23,ink,True,'left')
txt(.045,.789,'The sign of the second oscillator’s momentum changes what we predict for the first.',14,muted,False,'left')
for i,(kind,name) in enumerate([('positive','Positive reading'),('negative','Negative reading'),('ignore','Reading ignored')]):
    c=colors[i];x=.193+i*.307
    txt(x,.698,name,15,c,True)
    txt(x,.653,['Half of all readings','Half of all readings','Both signs combined'][i],11,muted)
    ax=fig.add_axes([x-.103,.315,.206,.31],facecolor=bg)
    ax.set_xlim(-1.65,1.65);ax.set_ylim(-1.65,1.65);ax.set_aspect('equal');ax.axis('off')
    ax.axhline(0,color='#9eafbf',lw=1);ax.axvline(0,color='#9eafbf',lw=1)
    ax.text(1.47,.07,'Q',color=muted,size=12);ax.text(.08,1.44,'P',color=muted,size=12)
    d1,d2,corr=delta(kind)
    ax.add_patch(Ellipse((0,0),2*np.sqrt(1+d1+corr),2*np.sqrt(1+d1-corr),angle=45,edgecolor=c,facecolor=c+'24',lw=2.6))
    if corr:ax.plot([-.8,.8],np.sign(corr)*np.array([-.8,.8]),ls='--',color=c,lw=1.4)
    txt(x,.309,'Covariance  '+(f'{corr:+.3f}'.replace('-','−') if corr else '0'),13,c,True)
    V=float(rows('thresholds')[0][kind])
    txt(x,.256,'Weighted stress  '+f'{V:+.4f}'.replace('-','−'),12,muted)
    txt(x,.185,'3 dimensions grow' if i==0 else 'Rapid contraction',15,c,True)
fig.add_artist(plt.Line2D([.045,.955],[.138,.138],color='#c4d1df',transform=fig.transFigure))
txt(.045,.094,'Ellipses show how the field Q and its momentum P fluctuate together. They summarize second moments only.',11,muted,False,'left')
txt(.045,.046,'Geometry with fluxes (0, 2, 4, 6)    •    Mean stress approximation    •    Model results only',11,muted,False,'left')
fig.savefig(root/'two-readings.png',dpi=185)
if (root/'lab.template').exists():
 data={k:rows(k) for k in ['catalogue','gravity','tests','thresholds']}
 (root/'pair-lab.html').write_text((root/'lab.template').read_text().replace('@data@',json.dumps(data,separators=(',',':'))))
