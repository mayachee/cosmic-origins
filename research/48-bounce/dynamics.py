"""Controls and continuous scan using the linear adjoint response."""
from bounce import *
from scipy.integrate import quad
# Linear response at release to position and velocity separately.
P=project(1.,[1.,0.])
V=project(1.,[0.,1.])
def coeff(m):
    # One vectorized sweep in the stable period.
    m=np.asarray(m)
    x=lin(np.ones_like(m),-xs,0.,[np.zeros_like(m),np.zeros_like(m)],m*m,bias)
    y=lin(np.ones_like(m),0.,xs,x,m*m)
    return P*y[0]+V*y[1]
def adjoint(m=1.,mode='physical'):
    def rhs(x,y):
        drag=3*tanh(x)
        if mode=='abs':drag=abs(drag)
        if mode=='off':drag=0.
        return [m*m*y[1],-y[0]+drag*y[1]]
    sol=solve_ivp(rhs,(xs,-xs),[P,V],rtol=1e-12,atol=1e-14,method='DOP853',dense_output=True)
    assert sol.success
    return sol.sol
def homogeneous(m=1.,s=0.,v=0.,pre=0.,post=0.,width=0.):
    # Stable scalar is free and massive until switch. Use canonical displacement
    # and dx velocity before the switch. Continue with the full angular potential.
    at=lin(1.,-xs,0.,[s,v],m*m,bias*pre)
    rel=lin(1.,0.,xs,at,m*m,bias*post)
    def ode(t,y):
        a,b=y
        w=1 if width==0 else .5*(1-cos(pi*min((t-xs)/width,1)))
        return b,-3*tanh(t)*b-(1-w)*m*m*a+w*2*kappa/H**2*sin(a)*(cos(a)-z)
    part=solve_ivp(ode,(xs,xs+8),rel/F,method='DOP853',rtol=1e-11,atol=1e-30,max_step=.025,dense_output=True)
    rest=solve_ivp(ode,(xs+8,xs+34),part.y[:,-1],method='DOP853',rtol=1e-11,atol=1e-15,max_step=.035,dense_output=True)
    assert part.success and rest.success
    return rest.y[0,-1],at,rel,part,rest
def main():
    print('Response of G to S, dS/dx at release',P,V)
    for mode in ['physical','abs','off']:
        K=adjoint(mode=mode)
        pre=bias*quad(lambda x:K(x)[1],-xs,0)[0]
        post=bias*quad(lambda x:K(x)[1],0,xs)[0]
        print('damping choice, pre, post and ratio',mode,pre,post,pre/post)
        if mode=='physical':
            assert abs(pre-response(before=1.)[-1])<1e-7
            assert abs(post-response(after=1.)[-1])<1e-7
            x=np.linspace(-xs,xs,601)
            np.savetxt(out/'kernel.csv',np.c_[x,np.cosh(x),np.tanh(x),K(x)[1]],delimiter=',',header='Ht,a_over_min,h_over_H,impulse_response',comments='')
    for label,kw in [('zero',{}),('velocity_plus',dict(v=.1)),('velocity_minus',dict(v=-.1)),('position_only',dict(s=.1)),('pre',dict(pre=1.)),('post',dict(post=1.)),('reverse_pre',dict(pre=-1.)),('opposite',dict(pre=1.,post=-1.)),('m3_pre',dict(m=3,pre=1.))]:
        a,b,r,part,rest=homogeneous(**kw)
        G=P*r[0]+V*r[1]
        print('Case, bounce S, bounce velocity (GeV^2), release S, release velocity (GeV^2), G, degrees',label,b[0],b[1]*H,r[0],r[1]*H,G,np.degrees(a))
        if label=='zero':assert a==0
        else:assert abs(a-np.sign(G)*th)<1e-8
    masses=np.linspace(.15,5.,971)
    y=coeff(masses)
    np.savetxt(out/'mass-scan.csv',np.c_[masses,y],delimiter=',',header='m_over_H,G_pre_GeV',comments='')
    for i in np.where(y[1:]*y[:-1]<0)[0]:
        r=brentq(lambda m:response(mass=m,before=1.)[-1],masses[i],masses[i+1])
        print('Sign crossing for positive pre pulse, m/H',r)
    for width in [0.,.05,.25,.5]:
        vals=[homogeneous(m=m,pre=1.,width=width)[0] for m in [1,2,3]]
        print('Ramp duration H dt and final degrees for mass/H 1,2,3',width,np.degrees(vals))
if __name__=='__main__':main()
