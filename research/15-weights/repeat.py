from history import *
import csv
from rank import base
def recheck(row):
    early=evolve(row,method='RK45',tol=1e-10)
    opposite=evolve(row,phi=-np.pi/2)
    return dict(flux=row['flux'],branch=row['branch'],K=row['K'],repeat=early['outcome'],reverse=opposite['outcome'],
                repeat_error=early['max_constraint'],reverse_error=opposite['max_constraint'],
                final_H_diff=abs(early['H']-row['H']),matched=early['outcome']==row['outcome'] and early['compact']==row['compact'])
if __name__=='__main__':
    with open(base/'histories.csv') as f:
        rows=list(csv.DictReader(f))
    for row in rows:
        for k in ['x1','x2','x3','x4','K','H']:row[k]=float(row[k])
    with ProcessPoolExecutor(max_workers=5) as pool:
        data=list(pool.map(recheck,rows))
    save('repeat.csv',data)
    print('Matches',sum(r['matched'] for r in data),'of',len(data), 'reversed',Counter(r['reverse'] for r in data))
    print('max residuals',*[max(r[k] for r in data) for k in ['repeat_error','reverse_error','final_H_diff']])
