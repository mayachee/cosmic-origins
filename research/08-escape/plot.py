from report import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import json
def records(n):
    with open(n+'.csv') as f:return [{k:(v if k=='variant' else float(v)) for k,v in r.items()} for r in csv.DictReader(f)]
scan=records('scan'); late=[r for r in records('controls') if r['variant']=='extended']
ink='#112c44';gray='#415e75';teal='#00756f';orange='#ac4b19';pale='#e5eef3'
fig=plt.figure(figsize=(9,6.65),dpi=175,facecolor='#fafcfd')
def label(x,y,s,size=11,c=ink,bold=False):
    fig.text(x,y,s,color=c,fontsize=size,weight='bold' if bold else 'normal')
def rect(x,y,w,h,c):
    fig.add_artist(plt.Rectangle((x,y),w,h,transform=fig.transFigure,facecolor=c))
label(.05,.94,'COSMIC ORIGINS     /     08                                    NINE EQUAL STARTING RADII',10,teal,True)
label(.05,.852,'How often do three grow and six stay small?',18,ink,True)
label(.05,.796,'Each setting follows the same 2,000 random seeds at interaction strength 0.4.',11,gray)
label(.05,.703,'Starting momentum',10,gray,True)
label(.325,.703,'First window',11,teal,True)
label(.655,.703,'Much later',11,orange,True)
for j,k in enumerate(K):
    a=next(r for r in scan if r['k']==k and r['gamma']==.4)
    y=.624-.088*j
    label(.05,y,f'k = {k:.2f}',12,ink,True)
    for x,r,c in [(.325,a,teal),(.655,late[j],orange)]:
        n=int(r['pass36'])
        rect(x,y-.004,.155,.029,pale)
        rect(x,y-.004,.155*n/400,.029,c)
        label(x+.166,y,f'{n/20:g}%  ({n})',10,c,True)
label(.05,.37,'Bars run from 0 to 20%. Parentheses give the number of runs passing both size tests.',10,gray)
rect(.05,.328,.90,.002,'#cedde5')
label(.05,.264,'What happened much later at k = 0.10?',13,ink,True)
colors=[teal,'#465f8d',orange,'#758899']
n=[323,277,1076,324]
assert [late[0]['split'+str(i)] for i in [3,4,9]]==n[:3]
x=.05
for count,c in zip(n,colors):
    w=.9*count/2000
    rect(x,.193,w,.042,c);x+=w
for x,name,c in zip([.05,.265,.482,.723],['3 large · 323','4 large · 277','9 large · 1,076','Other · 324'],colors):
    label(x,.142,name,10,c if c!='#758899' else gray,True)
label(.05,.078,'Large radii stayed at or above 5. Small radii stayed between 0.5 and 2 at every sample.',10,gray)
label(.05,.035,'The two windows cover model clock readings 7–9 and 22–24. All radii began at 1.',10,gray)
fig.savefig('nine-directions.png')
traces=[]
for seed in [100002,100005]:
    a=read('trace'+str(seed))[::8]
    traces.append([[round(s['s'],4)]+[float(f"{s['R'+str(i)]:.8g}") for i in range(1,10)] for s in a])
Path('escape-lab.html').write_text(Path('lab.template').read_text().replace('__DATA__',json.dumps([scan,late,traces])))
