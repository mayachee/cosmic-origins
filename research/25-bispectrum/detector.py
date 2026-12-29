"""Two-level truncation for each of three modes. Illustrates the distinction between two measurements."""
from theory import *
def vacuum(x):
    # x is the relative real amplitude of |111> in a normalized two-component test state.
    occ=x*x/(1+x*x)
    c=(2/pi)**1.5*2*x/(1+x*x)
    return dict(x=x,sign_parity=c,even=.5+c/2,triple_population=occ,number_parity=1-2*occ,
          number_memory=1-occ,sign_memory=.5+c/8)
def unitary_bias(angle,triplet):
    # Basis is |M,XYZ>. Rotate only |1,000> and |0,111>.
    U=np.eye(16,dtype=complex)
    U[7,7]=U[8,8]=np.cos(angle);U[7,8]=U[8,7]=-1j*np.sin(angle)
    initial=np.kron(np.eye(2)/2,triplet)
    rho=U@initial@U.conj().T
    return np.trace(rho[:8,:8]).real
def main():
    rows=[vacuum(i/100) for i in range(-100,101)]
    save('detector.csv',rows)
    for row in rows:
        a=row['x'];state=np.zeros(8);state[0]=1/sqrt(1+a*a);state[7]=a*state[0]
        rho=np.outer(state,state)
        assert abs(unitary_bias(pi/2,rho)-row['number_memory'])<1e-13
        ps=np.array([(1+(-1)**i.bit_count()*row['sign_parity'])/8 for i in range(8)])
        assert abs(unitary_bias(pi/2,np.diag(ps))-row['sign_memory'])<1e-13
    print('201 detector cases checked in both bases.')
if __name__=='__main__':main()
