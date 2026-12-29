import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np, json
from pathlib import Path
from readout import TIMES, LENGTHS, marked, WEAK, bias
navy='#132d43'
muted='#476174'
teal='#00766c'
orange='#b94b1a'
f=plt.figure(figsize=(11,7),facecolor='#f5f9fb')
def label(x,y,s,size=12,c=navy,b=False):
    f.text(x,y,s,fontsize=size,color=c,weight='bold' if b else 'normal',va='center')
label(.06,.94,'COSMIC ORIGINS    /    26       •       QUANTUM MEMORY',11,teal,True)
label(.06,.87,'Can a quantum record last?',25,navy,True)
label(.06,.806,'The detector writes as a trigger moves away. A returning trigger can erase the record.',13,muted)
label(.06,.732,'Probability all three memories are marked',13,navy,True)
label(.645,.732,'8 sites',12,orange,True)
label(.775,.732,'64 sites',12,teal,True)
a=f.add_axes([.123,.315,.81,.37])
a.set_xlim(0,20)
a.set_ylim(-.024,1.032)
a.set_yticks(np.arange(0,1.01,.25))
a.yaxis.set_major_formatter(PercentFormatter(1))
a.set_xticks(range(0,21,2))
a.tick_params(colors=muted,labelsize=11,length=0,pad=7)
a.grid(axis='y',color='#dae6ec')
for sp in a.spines.values():sp.set_visible(False)
a.axvline(10,color='#91a5b1',ls=':',lw=1.7)
for L,color,dy in [(64,teal,-.127),(8,orange,.12)]:
    a.plot(TIMES,marked(L,TIMES),lw=2.8,color=color)
    v=marked(L,10)
    a.scatter(10,v,s=68,color=color,edgecolor='white',zorder=5)
    a.text(10.32,v+dy,f'{v:.2%}',color=color,fontsize=12,weight='bold')
a.set_xlabel('Elapsed time in units of ℏ/J',fontsize=12,color=muted,labelpad=8)
label(.06,.175,'How well can we guess the sign at time 10 with 64 sites?',14,navy,True)
label(.06,.11,'91.48% correct',16,teal,True)
label(.06,.061,'Enlarged test signal (x = 1)',11,muted)
label(.49,.11,'50.00000076% correct',16,teal,True)
label(.49,.061,'Step 25 example (x ≈ 9.1 × 10⁻⁹)',11,muted)
label(.778,.94,'MODEL   /   8 LEVELS',10,muted,True)
f.savefig('record-lifetime.png',dpi=180)
data={L:np.round(marked(L,TIMES),14).tolist() for L in LENGTHS}
Path('readout-lab.html').write_text(Path('lab.template').read_text().replace('@DATA@',json.dumps(data,separators=(',',':'))))
print('Time 10, 64 sites, success percentages',*[100*(.5+bias(x,8,'sine',0,marked(64,10))) for x in [1,WEAK]])
