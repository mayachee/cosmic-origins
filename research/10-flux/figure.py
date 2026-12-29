from dynamics import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import json
data=np.genfromtxt(root/'trajectories.csv',delimiter=',',names=True)
ink='#102a41';gray='#415e75';teal='#007567';orange='#b84617';pale='#d9e5ec';blue='#4066a5'
fig=plt.figure(figsize=(9,7.2),dpi=180,facecolor='#fbfcfe')
def label(x,y,s,size=11,c=ink,bold=False):
    fig.text(x,y,s,fontsize=size,color=c,weight='bold' if bold else 'normal')
label(.05,.939,'COSMIC ORIGINS     /     10                                  CURVATURE AND MAGNETIC FLUX',9.7,teal,True)
label(.05,.854,'Can six dimensions settle at a fixed size?',19,ink,True)
label(.05,.8,'One flat direction and four spheres give nine spatial directions. Each sphere accounts for two.',10.5,gray)
for i,(idx,title,subtitle) in enumerate([(165,'Three expand','46 of 2,000 runs'),(0,'All nine expand','1,954 of 2,000 runs')]):
 x=.09+i*.48
 label(x,.719,title,14,ink,True);label(x,.678,subtitle,11,gray)
 ax=fig.add_axes([x,.325,.368,.315],facecolor='none')
 a=data[data['draw']==idx]
 ax.set_yscale('log');ax.set_xlim(0,60);ax.set_ylim(.8,1e5)
 ax.set_xticks([0,20,40,60]);ax.set_yticks([1,10,100,1000,10000,100000],['1','10','100','1,000','10,000','100k'])
 ax.minorticks_off();ax.tick_params(length=0,pad=6,labelsize=9,colors=gray)
 for sp in ax.spines.values():sp.set_visible(False)
 ax.grid(color=pale,lw=.8)
 for j in range(1,5):
  ax.plot(a['time'],a[f'R{j}'],color=teal if a[f'R{j}'][-1]<2 else orange,alpha=.95,lw=1.9)
 ax.plot(a['time'],a['flat'],lw=1.8,color=blue,linestyle='--')
 ax.set_xlabel('Model time',labelpad=6,color=gray)
 if not i:ax.text(29,2.6,'Radius ≈ 1.46',fontsize=10,color=teal,fontweight='bold')
for x,c,s in [(.055,teal,'Stable sphere radii'),(.369,orange,'Growing sphere radii'),(.71,blue,'Flat direction (dashed)')]:
 label(x,.198,s,10,c,True)
label(.05,.125,'The outcome depends on how the spheres start moving.',13,ink,True)
label(.05,.076,'In every three-direction case, at least two spheres started by shrinking. Equal expansion led to nine.',10,gray)
label(.05,.032,'Selected runs at λ = 0.775 and σ = 1. Sizes use a log scale. The test ran to time 200.',9.5,gray)
fig.savefig(root/'flux-test.png')
def pack(idx):
 a=data[data['draw']==idx]
 return [[float(f'{v:.8g}') for v in r] for r in zip(*[a[k] for k in ('time','flat','R1','R2','R3','R4')])]
with open(root/'scan.csv') as f:rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
(root/'flux-lab.html').write_text((root/'lab.template').read_text().replace('__DATA__',json.dumps([rows,pack(165),pack(0)],separators=(',',':'))))
