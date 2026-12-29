"""Independent sensitivity test of the added scalar at t=0.50."""
from experiment import *
if __name__=='__main__':
    out=[]
    for label,params in [('default',{}),('refined',dict(N=16384,dt=.0005,r=.72))]:
        for k in ['split','memory36','memory50','memory64']:
            m=Model(**cases()[k],**params)
            rows,_,u=trace(m,.50)
            d=rows[-1]
            out.append(dict(case=k,grid=label,t=.5,out=d['positive_velocity'],low_out=d['out0'],
              high_out=d['out1'],entropy=d['entropy'],max_edge=max(z['edge'] for z in rows)))
            if label=='refined':assert abs(out[-1]['out']-out[-5]['out'])<1e-5
    save('memory-test.csv',out)
