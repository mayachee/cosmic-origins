import csv,json
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
base=Path(__file__).parent
with open(base/'reruns.csv') as f:
 seven={(int(x['d']),float(x['eps']),int(x['index'])) for x in csv.DictReader(f) if x['seven_error'] and float(x['seven_error'])<1e-6}
rows=[]
for filename in ('sweep','counterexample'):
 with open(base/(filename+'.csv')) as f:
    for r in csv.DictReader(f):
        if float(r['eta'])!=.0001 or r.get('method','DOP853')!='DOP853' or float(r['eps'])==0:continue
        d=int(r.get('d',1))
        if r.get('outcome')=='other':
            assert (d,float(r['eps']),int(r['index'])) in seven
        achieved=(d if r['outcome']=='target' else 0 if r['outcome']=='contract' else 7) if d!=1 else (5 if r['result']=='5 growing' else 0)
        if d==1:assert r['result'] in ['5 growing','contract']
        rows.append([d,round(-__import__('math').log10(float(r['eps']))),int(r['index']),achieved,round(float(r['t_end']),4),[round(float(r['v'+str(i)]),4) for i in range(1,5)]])
assert len(rows)==598
names=['2, 4, 6, 8','2, 4, 5, 5','2, 3, 3, 3','2, 2, 2, 2','2, 4, 7, 7']
ink='#152e48';muted='#486177';bg='#f6f9fc';teal='#006c66';orange='#984514'
fig=plt.figure(figsize=(10.9,7.3),facecolor=bg)
def lab(x,y,w,size=13,c=ink,b=False,ha='left'):
 fig.text(x,y,w,fontsize=size,color=c,fontweight='bold' if b else 'normal',ha=ha,va='center')
lab(.055,.943,'COSMIC ORIGINS    /    14                                  HOMOGENEOUS SIMULATIONS',11,teal,True)
lab(.055,.861,'Does expansion survive a small disturbance?',23,ink,True)
lab(.055,.798,'Each cell counts how many of 26 changes in sphere sizes kept the original outcome.',13,muted)
lab(.055,.686,'Magnetic fluxes',12,muted,True)
lab(.337,.686,'Growing axes',12,muted,True,'center')
lab(.715,.724,'Size of the disturbance  ε',12,muted,True,'center')
for j,w in enumerate(['0.00001','0.0001','0.001']):
 lab(.532+j*.18,.673,w,12,muted,True,'center')
for i,d in enumerate([3,5,7,9,1]):
 y=.596-i*.087-(.034 if d==1 else 0)
 lab(.055,y,names[i],15,ink,True)
 lab(.337,y,str(5 if d==1 else d),16,ink,True,'center')
 for j in range(3):
    group=[v for v in rows if v[0]==d and v[1]==5-j]
    assert len(group)==26
    n=sum(v[3]==(d if d!=1 else 5) for v in group)
    x=.532+j*.18
    fig.add_artist(FancyBboxPatch((x-.084,y-.035),.168,.07,boxstyle='round,pad=0,rounding_size=0.01',linewidth=0,facecolor=teal if n==26 else '#f9dbbb' if n else '#e4ebf2',transform=fig.transFigure))
    lab(x,y,f'{n} / 26',14,'white' if n==26 else orange if n else muted,True,'center')
fig.add_artist(plt.Line2D([.055,.974],[.275,.275],color='#bfced8',transform=fig.transFigure))
lab(.055,.128,'The last case kept five axes growing as often as the first kept three at ε = 0.0001.',13,teal,True)
lab(.055,.065,'ε measures the combined change in log radii. The counts describe this sample only.',11,muted)
fig.savefig(base/'selection.png',dpi=180)
if (base/'lab.template').exists():
 (base/'selection-lab.html').write_text((base/'lab.template').read_text().replace('@ROWS@',json.dumps(rows,separators=(',',':'))))
