from analyze import *
import json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
with open('outcomes.csv') as f:
    results=[{k:(v if k=='rule' else float(v)) for k,v in r.items()} for r in csv.DictReader(f)]
ink='#132f45';gray='#476379';teal='#00786a';blue='#4969a4';rust='#b7471c';pale='#dbe4ec'
colors=[teal,blue,rust,pale]
fig=plt.figure(figsize=(9,6.2),dpi=180,facecolor='#fbfcfe')
def label(x,y,s,size=11,c=ink,bold=False):
    fig.text(x,y,s,color=c,fontsize=size,weight='bold' if bold else 'normal')
def rect(x,y,w,h,c):
    fig.add_artist(plt.Rectangle((x,y),w,h,transform=fig.transFigure,facecolor=c))
label(.05,.93,'COSMIC ORIGINS    /    09                                      COLLISION GEOMETRY',10,teal,True)
label(.05,.837,'What grows when string collisions get rarer?',18,ink,True)
label(.05,.775,'Each row follows 2,000 runs from nine equal radii. Only the collision rule changes.',11,gray)
names=['3 large, 6 small','4 large, 5 small','All 9 large','Other']
for x,c,name in zip([.05,.313,.58,.81],colors,names):
    rect(x,.68,.017,.025,c);label(x+.028,.68,name,10,ink,True)
for i,(law,title) in enumerate([('baseline','Original rule'),('mixed','Random orientations'),('cutoff','Hard cutoff')]):
    r=next(r for r in results if r['rule']==law and r['gamma']==.4)
    x=.328;y=.575-.128*i
    label(.05,y,title,11,ink,True)
    for key,c in zip(['split3','split4','all9','other'],colors):
        w=.62*r[key]/2000
        rect(x,y-.008,w,.045,c)
        if key=='all9':label(x+w/2-.063,y,f"{r[key]/20:g}% all nine",10,'white',True)
        x+=w
    label(.328,y-.048,f"{int(r['split3'])} with three large    /    {int(r['split4'])} with four    /    {int(r['all9']):,} with nine",10,gray)
rect(.05,.218,.9,.002,pale)
label(.05,.159,'Even with the hard cutoff, 203 runs ended the test with four large directions.',11,ink,True)
label(.05,.098,'Large radii stayed at or above 5. Small radii stayed between 0.5 and 2 at all 129 readings.',10,gray)
label(.05,.049,'Model clock 22–24   /   Initial momentum 0.25   /   Interaction strength 0.4   /   Illustrative model',9.5,gray)
fig.savefig('collision-test.png')
traces=[]
for seed in [100003,100004,100014]:
    a=readrun('cutoff',.4,f'seed{seed}_')[::4]
    traces.append([[r['s'],bin(int(r['winding_mask'])).count('1')]+[float(f"{r['R'+str(i)]:.7g}") for i in range(1,10)] for r in a])
Path('collision-lab.html').write_text(Path('lab.template').read_text().replace('__DATA__',json.dumps([results,traces],separators=(',',':'))))
