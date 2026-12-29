"""One inflationary cubic vertex, with finite-volume real Fourier modes."""
from pathlib import Path
import numpy as np
import csv
from math import sqrt,pi,cos,radians,comb
root=Path(__file__).resolve().parent
As=2.1e-9
def save(name,rows):
    with open(root/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def triangle(N,angle=0,eps=.001,box=1):
    # Periodic box L=2*pi*box, q=1. Integer box keeps all modes on the lattice.
    V=(2*pi*box)**3
    q=1.;k=float(N);r=sqrt(1+k*k);total=q+k+r
    ov=(1+(k/r)**2)*cos(2*radians(angle))
    if abs(ov)<1e-14:ov=0.
    H=sqrt(8*pi*pi*eps*As)
    Pz=H**2/(4*eps*q**3);Pk=H**2/k**3;Pr=H**2/r**3
    B=2*eps/H**2 *Pz*Pk*Pr*(k*r)**2*ov/total
    moment=B/sqrt(2*V*Pz*Pk*Pr)
    c=(2/pi)**1.5*moment
    return dict(N=N,angle=angle,epsilon=eps,box=box,overlap=ov,B_bulk=B,
                response=B/(Pz*Pk),moment=moment,sign_parity=c,even_excess=c/2,
                ideal_single_excess=c/8,ideal_nine_excess=9*comb(8,4)/256*c/8,
                isolated_triad_population=moment**2/4)
def main():
    rows=[triangle(N,a,e,b) for N in [2,4,8,16,32,64,128,256,512,1024]
          for a in range(0,91,5) for e in [.0001,.0005,.001,.002] for b in [1,2,4]]
    save('triangles.csv',rows)
    for N in [2,16,128,1024]:print(triangle(N))
if __name__=='__main__':main()
