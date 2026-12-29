from pathlib import Path
import numpy as np, csv, json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter
root=Path(__file__).resolve().parent
with (root/'trajectories.csv').open() as f:
    models={}
    for r in csv.DictReader(f):
        models.setdefault(r['model'],[]).append([float(r[k]) for k in ['time','A','B','lower_B','chi']])
ink='#102b42';gray='#466076';teal='#00756f';amber='#b44817';pale='#d3dfe7'
fig=plt.figure(figsize=(9,6.65),dpi=180,facecolor='#fafcfd')
def label(x,y,s,size=11,c=ink,bold=False):
    fig.text(x,y,s,color=c,fontsize=size,weight='bold' if bold else 'normal')
label(.058,.94,'COSMIC ORIGINS     /     07                                      FIXED DILATON',10,teal,True)
label(.058,.855,'Do the six wrapped directions stay small?',19,ink,True)
label(.058,.797,'All nine radii start at 1. Three grow quickly. Even the six held by strings keep growing.',11,gray)
ax=fig.add_axes([.12,.245,.605,.49],facecolor='none')
t,a,b,lo,_=np.array(models['fixed']).T
ax.set_xscale('log');ax.set_yscale('log')
ax.set_xlim(1,1e10);ax.set_ylim(.73,35000)
ax.set_xticks(10.**np.arange(0,11,2),['1','10²','10⁴','10⁶','10⁸','10¹⁰'])
ax.set_yticks([1,10,100,1000,10000],['1','10','100','1,000','10,000'])
ax.tick_params(length=0,labelsize=10,pad=8,colors=gray)
ax.minorticks_off()
ax.grid(color=pale,lw=.8)
for s in ax.spines.values():s.set_visible(False)
for y,c,tag,offset in [(a,teal,'3 free directions',0),(b,amber,'6 wrapped directions',11),(lo,gray,'Lower bound',-11)]:
    ax.plot(t+1,y,color=c,lw=2 if c==gray else 3,ls='--' if c==gray else '-')
    ax.scatter([1e10],[y[-1]],s=32,clip_on=False,color=c,zorder=5)
    ax.annotate(tag+'\n'+f'{y[-1]:,.2f} ×',(1e10,y[-1]),xytext=(11,offset),textcoords='offset points',ha='left',va='center',c=c,fontsize=10,weight='bold',annotation_clip=False)
ax.set_xlabel('Elapsed model time + 1',color=gray,labelpad=8)
label(.045,.745,'Radius',9,gray,True)
label(.058,.082,'If the three free radii grow 1,000-fold, the six wrapped radii grow at least 10-fold.',11,ink,True)
label(.058,.036,'Symmetric example with fixed winding assignments. Both axes use logarithmic scales.',10,gray)
fig.savefig(root/'six-radii.png')
data={k:[[float(f'{v:.9g}') for v in row] for row in rs] for k,rs in models.items()}
(root/'dilaton-lab.html').write_text((root/'lab.template').read_text().replace('__DATA__',json.dumps(data,separators=(',',':'))))
