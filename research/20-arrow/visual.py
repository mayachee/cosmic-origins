from pathlib import Path
import csv,json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
base=Path(__file__).resolve().parent
data=json.loads((base/'data.json').read_text())
for r in csv.DictReader(open(base/'registers.csv')):
    k=r['case']
    if k in ('one','varied_fine'):continue
    data.setdefault(k,[]).append({key:float(r[key]) for key in ('t','accuracy','information')})
runs={k:[[round(x['accuracy'],10),round(x['information'],10)] for x in series] for k,series in data.items()}
assert len(runs)==12 and all(len(v)==141 for v in runs.values())
if (base/'lab.template').exists():
    (base/'arrow-lab.html').write_text((base/'lab.template').read_text().replace('@DATA@',json.dumps(runs,separators=(',',':'))))
navy='#122d45';teal='#00695f';rust='#a84313';gray='#496477';bg='#f8fbfc'
fig=plt.figure(figsize=(11.5,7.4),facecolor=bg)
def lab(x,y,s,z=12,c=navy,b=False,ha='left'):
    fig.text(x,y,s,fontsize=z,color=c,weight='bold' if b else 'normal',ha=ha,va='center')
lab(.064,.934,'COSMIC ORIGINS   /   20                                      THE ARROW OF TIME',11,teal,True)
lab(.064,.843,'A memory can form on either side of zero',23,navy,True)
lab(.064,.767,'The memory starts blank at zero. Each curve shows how often it identifies the correct matter state.',12.3,gray)
ax=fig.add_axes([.124,.27,.81,.37],facecolor=bg)
ax.set_ylim(.475,1.024)
ax.set_xlim(-.7,.7)
ax.set_yticks([.5,.6,.7,.8,.9,1])
ax.yaxis.set_major_formatter(PercentFormatter(1,0))
ax.grid(axis='y',color='#dce6ee')
ax.set_xticks([-.70,-.48,-.25,0,.25,.48,.70],['−0.70','−0.48','−0.25','0','+0.25','+0.48','+0.70'])
ax.tick_params(length=0,pad=7,labelsize=11,colors=gray)
ax.spines[:].set_visible(False)
ax.axvline(0,color=gray,ls=':',lw=1.3)
for key,color,style,title in [('write',teal,'-','One memory'),('varied',rust,'--','Nine memories at varied rates')]:
    ax.plot([r['t'] for r in data[key]],[r['accuracy'] for r in data[key]],style,color=color,lw=3,label=title)
ax.legend(ncol=2,loc='lower center',bbox_to_anchor=(.5,1.015),frameon=False,fontsize=11.5,labelcolor=navy)
ax.scatter([-.48,0,.48],[runs['write'][i][0] for i in [22,70,118]],s=58,c=teal,zorder=5)
ax.set_xlabel('Clock reading in model units',color=gray,labelpad=11,fontsize=12)
ax.set_ylabel('Readout accuracy',color=gray,labelpad=9,fontsize=12)
lab(.064,.109,'One memory reaches 99.84% at both −0.48 and +0.48. At zero, guessing gives 50%.',12.1,navy,True)
lab(.064,.054,'Simulated reversible model   •   The nine memories use more total coupling   •   Zero is a chosen preparation time',10.4,gray)
fig.savefig(base/'memory-arrow.png',dpi=180)
