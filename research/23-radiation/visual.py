from experiment import *
import json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
navy='#122d45';teal='#00695f';rust='#ac4618';gray='#496477';bg='#f8fbfc'
fig=plt.figure(figsize=(11.6,7.1),facecolor=bg)
def lab(x,y,s,z=12,c=navy,b=False,ha='left'):
    fig.text(x,y,s,fontsize=z,color=c,weight='bold' if b else 'normal',ha=ha,va='center')
lab(.061,.93,'COSMIC ORIGINS   /   23                                    RADIATION AND GRAVITY',11,teal,True)
lab(.061,.844,'What makes the memory reliable?',24,navy,True)
lab(.061,.765,'The same universe model gives two answers when we change which energy we penalize.',12.5,gray)
ax=fig.add_axes([.125,.277,.595,.395],facecolor=bg)
ax.set_ylim(.46,1.038);ax.set_xlim(0,.12)
ax.set_yticks(np.arange(.5,1.01,.1));ax.yaxis.set_major_formatter(PercentFormatter(1,0))
ax.grid(axis='y',color='#dce6ee',zorder=0)
ax.set_xticks(np.arange(0,.121,.02));ax.tick_params(length=0,pad=7,labelsize=11,colors=gray)
ax.spines[:].set_visible(False)
x=np.linspace(0,.12,241)
ax.plot(x,canonical(x)[:,1],color=teal,lw=3)
ax.plot(x,x*0+.5,color=rust,lw=2.8,ls='--')
ax.axvline(.1,color=gray,ls=':',lw=1.5)
for y,c in [(canonical(.1)[1],teal),(.5,rust)]:ax.scatter(.1,y,color=c,s=60,zorder=4)
ax.set_xlabel('Strength of the energy penalty (β)',color=gray,labelpad=10,fontsize=12)
ax.set_ylabel('Correct majority vote',color=gray,labelpad=10,fontsize=12)
lab(.758,.657,'At β = 0.10',12,navy,True)
lab(.758,.542,'Total energy*',12,teal,True)
lab(.758,.467,'99.07%',22,teal,True)
lab(.758,.366,'Radiation + waves',12,rust,True)
lab(.758,.291,'50.00%',22,rust,True)
lab(.061,.136,'*The first rule counts energy stored in the memory. This favors zeros before writing begins.',11.5,navy,True)
lab(.061,.065,'Nine bits   •   Equal input odds   •   Exponential weighting   •   At β = 0 the graph shows the limit from above',10.5,gray)
fig.savefig(base/'energy-and-memory.png',dpi=180)
if (base/'lab.template').exists():
    data={}
    for r in csv.DictReader(open(base/'cutoffs.csv')):
        key='/'.join(r[k] for k in ['density','cap','boundary','Q','J'])
        data[key]=[float(r[k]) for k in ['total_best','bath_best','total_blank','bath_blank']]
    (base/'radiation-lab.html').write_text((base/'lab.template').read_text().replace('@DATA@',json.dumps(data,separators=(',',':'))))
