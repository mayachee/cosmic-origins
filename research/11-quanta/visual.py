from evolve import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import json
p=np.loadtxt(root/'permutations.csv',delimiter=',',skiprows=1)
h=initial((np.array(MIX)/3)**2,VEL)[4,0]
ink='#142e45';gray='#476079';teal='#006f64';orange='#aa4118';pale='#d4e0e9'
fig=plt.figure(figsize=(9,6.8),dpi=180,facecolor='#fbfcfe')
def label(x,y,s,size=11,c=ink,bold=False,ha='left'):
    fig.text(x,y,s,fontsize=size,color=c,weight='bold' if bold else 'normal',ha=ha)
def rect(x,y,w,r,c):
    fig.add_artist(plt.Rectangle((x,y),w,r,transform=fig.transFigure,facecolor=c))
label(.05,.94,'COSMIC ORIGINS    /    11                                      QUANTIZED MAGNETIC FLUX',9.5,teal,True)
label(.05,.858,'The same fluxes allow four different outcomes',18,ink,True)
label(.05,.8,'Each sphere starts at radius 2. Each swap exchanges two starting rates from the first row.',10.8,gray)
label(.05,.76,'Negative rates mean initial contraction. The colors show what happens much later.',10.8,gray)
label(.05,.682,'Assignment',10,gray,True)
for i,n in enumerate(MIX): label(.302+i*.13,.682,f'Flux {n}',10,gray,True,'center')
label(.864,.682,'Growing axes',10,gray,True,'center')
for j,(idx,desc) in enumerate([(1,'Initial order'),(2,'Swap 6 and 8'),(6,'Swap 4 and 8'),(22,'Swap 2 and 8')]):
    y=.6-j*.096;row=p[idx-1]
    label(.05,y,desc,10.5,ink,True)
    for i,rate in enumerate(row[3:7]+h):
        x=.302+i*.13;small=row[7+i]>.01
        rect(x-.060,y-.024,.12,.072,'#d9f1ed' if small else '#feeadc')
        label(x,y,('%+.3f'%rate).replace('-','−'),11,teal if small else orange,True,'center')
    label(.864,y,str(int(row[0])),15,ink,True,'center')
for x,c,name in [(.05,'#d9f1ed','Sphere settles at a fixed radius'),(.51,'#feeadc','Sphere expands')]:
    rect(x,.222,.024,.032,c)
    label(x+.035,.226,name,10,gray,True)
rect(.05,.18,.90,.002,pale)
label(.05,.120,'One flat axis always expands. Each growing sphere adds two more directions.',11,ink,True)
label(.05,.068,'Across all 24 assignments, one produced 3 growing axes, seven produced 5, ten produced 7, and six',10,gray)
label(.05,.033,'produced 9. These are counts for a chosen set of starting rates, not cosmological probabilities.',10,gray)
fig.savefig(root/'flux-swaps.png')
with open(root/'histories.csv') as f:
    trajectories=[[] for _ in range(24)]
    for r in csv.DictReader(f):
        if float(r['time'])%1==0:
            trajectories[int(r['assignment'])-1].append([float('%.7g'%float(r[k])) for k in ['flat','R1','R2','R3','R4']])
rows=[dict(d=int(r[0]),offsets=r[3:7].tolist(),history=t) for r,t in zip(p,trajectories)]
(root/'quanta-lab.html').write_text((root/'lab.template').read_text().replace('__DATA__',json.dumps([h,rows],separators=(',',':'))))
