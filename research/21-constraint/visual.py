from constraint import *
import json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
palette=['#00695f','#ac4618']
navy='#122d45';teal,rust=palette;gray='#496477';bg='#f8fbfc'
fig=plt.figure(figsize=(11.6,7.25),facecolor=bg)
def lab(x,y,s,z=12,c=navy,b=False,ha='left'):
    fig.text(x,y,s,fontsize=z,color=c,weight='bold' if b else 'normal',ha=ha,va='center')
lab(.061,.93,'COSMIC ORIGINS   /   21                                        INITIAL CONDITIONS',11,teal,True)
lab(.061,.843,'A reliable memory can start with some ones',22,navy,True)
lab(.061,.767,'To store 0, leave the nine bits alone. To store 1, flip every bit. Read the result by majority vote.',12.4,gray)
w=counts()[:77].sum(axis=0)
p=(w/sum(w)).astype(float)
ax=fig.add_axes([.105,.275,.83,.345],facecolor=bg)
ax.set_ylim(0,.535);ax.set_xlim(-.55,9.55)
ax.set_yticks([0,.1,.2,.3,.4,.5])
ax.yaxis.set_major_formatter(PercentFormatter(1,0))
ax.grid(axis='y',color='#dce6ee',zorder=0)
ax.set_xticks(range(10));ax.tick_params(length=0,pad=7,labelsize=11,colors=gray)
ax.spines[:].set_visible(False)
ax.axvline(4.5,color=gray,ls=':',lw=1.6)
for x,color,title in [(2,teal,'Read as 0  ·  0 to 4 ones'),(7,rust,'Read as 1  ·  5 to 9 ones')]:
    ax.text(x,.576,title,weight='bold',color=color,ha='center',size=12)
for i,h in enumerate([p,p[::-1]]):
    ax.bar(np.arange(10)+(i-.5)*.37,h,width=.36,color=palette[i],zorder=3)
ax.set_xlabel('Number of ones after writing',color=gray,labelpad=10,fontsize=12)
lab(.056,.70,'',10)
lab(.061,.153,'The register starts completely blank only 0.69% of the time. The majority vote is correct 99.20% of the time.',11.2,navy,True)
lab(.061,.094,'Green bars show the distribution for a 0 input. Orange bars show it for a 1 input. Each color sums to 100%.',10.6,gray)
lab(.061,.041,'Finite model   •   Equal input probabilities   •   Assumed initial limit J = 76 and cost d = 8   •   Full flip',10.2,gray)
fig.savefig(base/'constraint-memory.png',dpi=180)
if (base/'lab.template').exists():
    data={}
    for d in [0,1,2,4,8,12]:
        data[d]=[]
        for w in counts(d).cumsum(axis=0):
            a=sum(w)
            data[d].append([float(v/a) for v in w]+[log2(2**105/a)])
    (base/'constraint-lab.html').write_text((base/'lab.template').read_text().replace('@DATA@',json.dumps(data,separators=(',',':'))))
