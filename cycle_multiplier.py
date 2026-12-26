"""Independent numerical estimate only. See cycle_check.py for the interval test."""
from math import cos, pi, sqrt


def full_cycle(a, H, momentum, steps):
    def rhs(theta, radius, rate):
        c = cos(theta)
        V = 1 + 4*c*c/3
        v = sqrt(6*(rate**2+1/radius**2)-2*V-momentum**2/radius**6)
        g = sqrt(4-2*c**4)/v
        return g*radius*rate, g*(V-3*rate**2-2/radius**2)

    h = pi/steps
    for i in range(steps):
        x = i*h
        b,c = rhs(x,a,H)
        d,e = rhs(x+h/2,a+h*b/2,H+h*c/2)
        f,g = rhs(x+h/2,a+h*d/2,H+h*e/2)
        j,k = rhs(x+h,a+h*f,H+h*g)
        a += h*(b+2*d+2*f+j)/6
        H += h*(c+2*e+2*g+k)/6
    return a,H


def estimate(n, eps):
    r = 1.1824534025305
    a = 3/sqrt(8+r*r)
    p = sqrt(2/3)*a**3
    def derivative(da, dh):
        pos = full_cycle(a+da,dh,p,n)
        neg = full_cycle(a-da,-dh,p,n)
        return tuple((x-y)/(2*eps) for x,y in zip(pos,neg))
    A,C = derivative(eps,0)
    B,D = derivative(0,eps)
    # At the exact periodic orbit, time reversal gives det = 1.
    tr = A+D
    return (tr+sqrt(tr**2-4))/2


if __name__ == '__main__':
    for n in (1024,2048,4096):
        for h in (1e-8,1e-9):
            print(n,h,estimate(n,h))
