from field import *
import json
modes=[]
for mu in [1,.25,.5,2,4]:
    for j in [0,1,2]:
        z=mode(mu,j)
        times=np.linspace(0,6,241)
        f,b,g,d,I,J,K=z.sol(times)
        w=j*j/np.cosh(times)**2
        data=np.stack([I,J,K,b*b+w*f*f,d*d+w*g*g,b*d+w*f*g],axis=1)
        modes.append(dict(mu=mu,j=j,data=data.round(13).tolist(),end=z.y[-3:,-1].tolist()))
(root/'field-lab.html').write_text((root/'lab.template').read_text().replace('@data@',json.dumps(modes,separators=(',',':'))))
