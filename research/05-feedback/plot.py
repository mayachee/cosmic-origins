import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import csv
root=Path(__file__).resolve().parent
rows=[r for r in csv.DictReader((root/'comparison.csv').open()) if float(r['a'])==.6]
ink='#142c45';soft='#435f77';teal='#007369';warm='#ae471d';blue='#aac5da'
fig=plt.figure(figsize=(9,6.45),dpi=180)
def label(x,y,msg,size=11,color=ink,bold=False,align='left'):
    fig.text(x,y,msg,fontsize=size,color=color,weight='bold' if bold else 'normal',ha=align)
def bar(x,y,w,h,c):
    fig.add_artist(plt.Rectangle((x,y),w,h,transform=fig.transFigure,facecolor=c))
label(.05,.936,'COSMIC ORIGINS    /    NINE COMPACT DIRECTIONS',10,teal,True)
label(.05,.845,'The fourth release usually comes early',21,ink,True)
label(.05,.784,'Of 12,000 baseline runs, 4,108 released at least four directions by the endpoint.',11,soft)
r=rows[0];n=int(r['n4']);q=float(r['before_any_doubles'])
bar(.05,.677,.90,.067,blue);bar(.05,.677,.9*q,.067,teal)
label(.063,.699,'98.5%    before any radius doubled',12,'white',True)
label(.05,.63,'4,047 early releases',11,teal,True)
label(.95,.63,'61 after a radius doubled',11,soft,True,'right')
bar(.05,.58,.9,.002,'#cedbe5')
label(.05,.507,'Does adding geometric feedback favor exactly three?',15,ink,True)
label(.05,.449,'All runs, grouped by number of directions released',10.8,soft)
for x,c,t in [(.05,'#dbe4ed','0–2'),(.25,teal,'Exactly 3'),(.52,warm,'4 or more')]:
    bar(x,.387,.021,.024,c);label(x+.03,.39,t,10,ink,True)
for j,(idx,name) in enumerate([(0,'Baseline'),(2,'Fixed positions'),(3,'Reshuffled positions'),(4,'Suppression only')]):
    row=rows[idx]; y=.309-.066*j
    label(.05,y+.005,name,10.7,ink,True)
    x=.337
    for k,(fraction,col) in enumerate([(1-float(row['at_least3']),'#dbe4ed'),(float(row['exact3']),teal),(float(row['at_least4']),warm)]):
        w=.615*fraction;bar(x,y,w,.048,col)
        label(x+w/2,y+.011,f'{100*fraction:.1f}%',9.5,ink if k==0 else 'white',True,'center')
        x+=w
label(.05,.049,'12,000 paired simulations per rule. Strength 0.6, interaction width 0.3 for modified rules, endpoint u = 14.',9,soft)
fig.savefig(root/'fourth-release.png')
