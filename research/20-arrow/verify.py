from arrow import *
from scipy.fft import ifft
def direct():
    # Propagate the high scalar in the actual readout basis, starting from
    # each of the two possible pure inputs for the maximally mixed check.
    m=model()
    angle=(m.V[1]-m.V[2])*m.dt/(4*m.hb)
    a=np.exp(-1j*(m.V[1]+m.V[2])*m.dt/(4*m.hb))
    co,si=a*np.cos(angle),-1j*a*np.sin(angle)
    def half(z):return co*z+si*z[:,::-1]
    y=np.eye(2)[:,:,None]*2*m.start[1]
    rows=json.loads((base/'data.json').read_text())['write']
    errors=[]
    for i in range(701):
        if i:y=half(ifft(fft(half(y))*m.kin))
        if i%10:continue
        rho=y@y.conj().transpose(0,2,1)
        r=rows[70+i//10]
        errors.extend([abs((1+rho[0,1,1])/2-r['accuracy']),abs(2*rho[0,1,0].imag-r['imag']),
                       np.max(abs(rho.mean(axis=0)-np.eye(2)/2))])
    print('readout basis and mixed pointer max discrepancy',max(errors))
    assert max(errors)<1e-10
def convergence():
    data=json.loads((base/'data.json').read_text())
    for k in ['write','outward']:
        m=model(**cases[k],dt=.0005,N=16384,r=.70)
        errors=[]
        for sign in [-1,1]:
            u=m.start
            for j in range(1,71):
                u=m.advance(u,m.n(.01),back=sign<0)
                d=read(m,u,sign*j/100)
                errors.append(abs(d['accuracy']-data[k][70+sign*j]['accuracy']))
        print(k,'refinement',max(errors))
        assert max(errors)<1e-5
def histories():
    results=[]
    for k in ('write','off','flat'):
        m=model(**cases[k])
        for motion in [True,False]:
            r,D=m.hist(late,True,motion)
            results.append(dict(case=k,kind='motion' if motion else 'size',**r))
            if k=='write':
                # Independently evolve each populated X sector and mix
                # them as would the maximally mixed memory.
                mix=np.zeros_like(D)
                for s,w in zip(m.s,m.w):
                    q=Model(s=[s],w=[1.])
                    mix+=w*q.hist(late,False,motion)[1]
                err=np.max(abs(D-mix))
                print('history matrix matched mixed',motion,err)
                assert err<1e-11
    save('histories.csv',results)
if __name__=='__main__':
    direct()
    convergence()
    histories()
