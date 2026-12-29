from rank import base
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import csv,json
def read(name):
    with open(base/name) as f:return list(csv.DictReader(f))
S=read('sensitivity.csv');D=read('histories.csv')
def find(l,rule,sign):return next(r for r in S if round(1000*float(r['cosmological_constant']))==l and r['flux_rule']==rule and r['sign']==sign)
navy='#142c46';muted='#47617a';bg='#f6f9fc'
colors={'3':'#026b62','5':'#3461a0','7':'#85467c','9':'#9b501e'}
fig=plt.figure(figsize=(11,6.5),facecolor=bg)
def label(x,y,text,size=13,color=navy,bold=False,align='left'):
 fig.text(x,y,text,fontsize=size,color=color,fontweight='bold' if bold else 'normal',ha=align,va='center')
label(.048,.934,'COSMIC ORIGINS    /    15                                      SEMICLASSICAL MODEL',11,colors['3'],True)
label(.048,.836,'How many dimensions grow after the pulse?',23,navy,True)
label(.048,.758,'Each number shows the outcome for the highest-ranked starting geometry in that column.',13,muted)
label(.048,.622,'Ranking rule',12,muted,True)
label(.629,.675,'Cosmological constant λ in model units',12,muted,True,'center')
for j in range(11):
 x=.314+j*.062
 label(x,.608,f'.{770+j}',11,navy if j==5 else muted,j==5,'center')
for i,(rule,sign,caption,sub) in enumerate([('inclusive','+','Larger volume','Zero flux allowed'),('positive','+','Larger volume','All fluxes nonzero'),('inclusive','-','Smaller volume','Either flux choice')]):
 y=.514-i*.136
 label(.048,y+.018,caption,13,navy,True);label(.048,y-.025,sub,11,muted)
 for j in range(11):
    n=find(770+j,rule,sign)['outcome']
    if sign=='-':assert n==find(770+j,'positive',sign)['outcome']
    x=.314+j*.062
    fig.add_artist(FancyBboxPatch((x-.028,y-.049),.056,.098,boxstyle='round,pad=0,rounding_size=.008',transform=fig.transFigure,linewidth=0,facecolor=colors[n]))
    label(x,y,n,16,'white',True,'center')
fig.add_artist(FancyBboxPatch((.593,.177),.062,.478,boxstyle='round,pad=0,rounding_size=.01',transform=fig.transFigure,linewidth=1.7,edgecolor=navy,facecolor='none'))
label(.048,.11,'The outlined column is our original setting. Changing λ from 0.775 to 0.777 shifts the first row from 3 to 5.',11,navy,True)
label(.048,.05,'All runs use the same imposed +90° phase. The ranking compares individual geometries. No probabilities are inferred.',10,muted)
fig.savefig(base/'quantum-ranking.png',dpi=185)
if (base/'lab.template').exists():
 (base/'quantum-lab.html').write_text((base/'lab.template').read_text().replace('@data@',json.dumps([S,D],separators=(',',':'))))
