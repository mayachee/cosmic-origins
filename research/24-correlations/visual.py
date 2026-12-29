from model import base,csv,np
import json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
navy='#122d45';teal='#00695f';rust='#ac4618';gray='#496477';bg='#f8fbfc'
def rows(file):
    with open(base/file) as stream:return list(csv.DictReader(stream))
data={}
for r in rows('dynamics.csv'):
    key=r['model']+'/'+r['parity']
    data.setdefault(key,[]).append([round(float(r[k]),11) for k in ['zero','majority','best','string_entropy']])
for r in rows('bosons.csv'):
    key=r['initial']+'/'+r['parity']
    z,p=[float(r[k]) for k in ['zero','majority_9']]
    data.setdefault(key,[]).append([round(v,11) for v in [z,p,max(p,1-p)]])
assert len(data)==16 and all(len(a)==401 for a in data.values())
fig=plt.figure(figsize=(11.6,7.25),facecolor=bg)
def lab(x,y,s,z=12,c=navy,b=False,ha='left'):
    fig.text(x,y,s,fontsize=z,color=c,weight='bold' if b else 'normal',ha=ha,va='center')
lab(.055,.932,'COSMIC ORIGINS   /   24                               INFORMATION AND GRAVITY',11,teal,True)
lab(.055,.842,'Hidden correlations can bias a random memory',22.1,navy,True)
lab(.055,.765,'Each field mode looks random on its own. The pattern across three modes changes what the memory does.',11.8,gray)
ax=fig.add_axes([.115,.29,.53,.356],facecolor=bg)
ax.set_ylim(.318,.685);ax.set_xlim(0,1)
ax.set_yticks([.35,.40,.45,.5,.55,.6,.65]);ax.yaxis.set_major_formatter(PercentFormatter(1,0))
ax.grid(axis='y',color='#dce6ee',zorder=0);ax.set_xticks([0,.25,.5,.75,1],['0','¼','½','¾','1'])
ax.tick_params(length=0,pad=7,labelsize=11,colors=gray);ax.spines[:].set_visible(False)
ax.axvline(.5,color=gray,ls=':',lw=1.2)
for sign,col in [(1,teal),(-1,rust)]:
    y=np.array(data['weak_waves/'+str(sign)])[200:,0]
    ax.plot(np.linspace(0,1,201),y,color=col,lw=3)
    ax.scatter(.5,y[100],color=col,s=55,zorder=5)
ax.axhline(.5,color=gray,ls='--',lw=1.8)
ax.set_xlabel('Interaction time in units of π',color=gray,labelpad=9,fontsize=12)
ax.set_ylabel('Chance a memory bit reads 0',color=gray,labelpad=9,fontsize=12)
lab(.681,.671,'At the marked time',13,navy,True)
for y,label,c,v in [(.573,'Even pattern',teal,'62.50%'),(.438,'Independent modes',gray,'50.00%'),(.303,'Odd pattern',rust,'37.50%')]:
    lab(.681,y,label,11.5,c,True);lab(.681,y-.052,v,17,c,True)
lab(.055,.149,'Model check   /   When the modes can hold more excitations, the odd pattern also favors zero.',12,navy,True)
lab(.055,.085,'Curves show the two-level model with nine memory bits and a shared geometry. Each value is a single-bit probability.',10.4,gray)
fig.savefig(base/'correlation-transfer.png',dpi=180)
if (base/'lab.template').exists():
    (base/'correlation-lab.html').write_text((base/'lab.template').read_text().replace('@DATA@',json.dumps(data,separators=(',',':'))))
