"""Computer-assisted existence and instability check for a closed FLRW orbit.
Run with Python 3.9+ (standard library). See cycles.md for assumptions and proof.
"""
from math import isqrt

S = 10**36


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


class I:
    """Closed intervals in integer units of 1/S, rounded outwards."""
    __slots__ = ('l', 'h')

    def __init__(self, low, high):
        require(low <= high, "empty interval")
        self.l, self.h = low, high

    def __repr__(self):
        # Floats only for display.
        return f'[{self.l/S:.14g}, {self.h/S:.14g}]'

    def __add__(self, b):
        if isinstance(b, int):
            return I(self.l+b*S, self.h+b*S)
        return I(self.l+b.l, self.h+b.h)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        if isinstance(b, int):
            p, q = self.l*b, self.h*b
            return I(min(p,q), max(p,q))
        p = (self.l*b.l, self.l*b.h, self.h*b.l, self.h*b.h)
        return I(min(p)//S, -(-max(p)//S))

    __rmul__ = __mul__

    def __truediv__(self, b):
        if isinstance(b, int):
            require(b > 0, "positive divisor required")
            return I(self.l//b, -(-self.h//b))
        return self * b.inv()

    def inv(self):
        require(self.l > 0, "nonpositive denominator")
        return I(S*S//self.h, -((-S*S)//self.l))

    def sqrt(self):
        require(self.l > 0, "nonpositive radicand")
        return I(isqrt(S*self.l), isqrt(S*self.h)+1)

    def inside(self, b):
        return b.l < self.l and self.h < b.h


ZERO, ONE = I(0, 0), I(S, S)


def prod(a, b, n):
    return sum((a[i]*b[n-i] for i in range(n+1)), ZERO)


def inverse(a, out, n):
    out.append(a[0].inv() if n == 0 else
               -sum(a[i]*out[n-i] for i in range(1,n+1))/a[0])


def root(a, out, n):
    out.append(a[0].sqrt() if n == 0 else
               (a[n]-sum(out[i]*out[n-i] for i in range(1,n)))/(2*out[0]))


def series(x0, a0, H0, p2, order, check=False):
    """Normalized Taylor coefficients of (a,H,t), independent x = tan(theta/2)."""
    x = [x0, ONE] + [ZERO]*order
    a, H, time = [a0], [H0], [ZERO]
    den, invden, c, c2, F2, F = ([] for _ in range(6))
    ia, ia2, ia3, v2, v, iv = ([] for _ in range(6))
    g, G, aH, Y = ([] for _ in range(4))
    for n in range(order):
        one = ONE if n == 0 else ZERO
        den.append(one+prod(x,x,n))
        inverse(den, invden, n)
        c.append(2*invden[n]-one)
        c2.append(prod(c,c,n))
        V = one + 4*c2[n]/3
        F2.append(4*one-2*prod(c2,c2,n))
        root(F2, F, n)
        inverse(a, ia, n)
        ia2.append(prod(ia,ia,n))
        ia3.append(prod(ia,ia2,n))
        H2 = prod(H,H,n)
        v2.append(6*(H2+ia2[n])-2*V-p2*prod(ia3,ia3,n))
        root(v2, v, n)
        inverse(v, iv, n)
        g.append(2*prod(F,invden,n))
        G.append(prod(g,iv,n))
        aH.append(prod(a,H,n))
        Y.append(V-3*H2-2*ia2[n])
        if n == 0 and check:
            # Positive off-diagonal entries of the fixed momentum Jacobian.
            L = (6*ia3[0]-3*p2*ia3[0]*ia3[0]*ia[0])/v2[0]
            require((v2[0]-6*H2).l > 0, "upper off-diagonal")
            require((4*ia3[0]+L*Y[0]).l > 0, "lower off-diagonal")
        a.append(prod(G,aH,n)/(n+1))
        H.append(prod(G,Y,n)/(n+1))
        time.append(G[n]/(n+1))
    return a,H,time


def enclose(r, N=256, order=12):
    """Each step proves a tube by first exit, then applies Taylor's theorem."""
    require(S % N == 0, "step must be exact")
    h = ONE/N
    a = (9*ONE/(8+r*r)).sqrt()
    p = a*a*a
    p2 = 2*p*p/3
    H = t = ZERO
    require((7*ONE-2*(r*r+1)).l > 0, "initial minimum")
    for i in range(N):
        x = h*i
        X = I(x.l,x.h+h.h)
        pad = I(-2*h.h,2*h.h)
        A, B = a+pad,H+pad
        bound = series(X,A,B,p2,order,True)
        for start, box, slope in [(a,A,bound[0][1]), (H,B,bound[1][1])]:
            require((start+I(0,h.h)*slope).inside(box), f'tube at {i}')
        # H is positive inside the half-cycle of the root. At its ends
        # check strict monotonicity instead, since H vanishes there.
        if B.l <= 0:
            sign = 1 if 2*i < N else -1
            require((bound[1][1]*sign).l > 0, f'slope at {i}')
        base = series(x,a,H,p2,order-1)
        def advance(j):
            y = bound[j][order]
            for term in reversed(base[j]):
                y = y*h+term
            return y
        a,H,dt = map(advance,range(3))
        t = t+dt
    return a,H,t


if __name__ == '__main__':
    lo, hi = 11824534025*S//10**10, 11824534026*S//10**10
    al, hl, tl = enclose(I(lo,lo))
    ah, hh, th = enclose(I(hi,hi))
    print('H at the two endpoints',hl,hh)
    require(hl.l > 0 and hh.h < 0, "failed to bracket root")
    a,H,t = enclose(I(lo,hi))
    require((a*a).h < 2*S, "turnaround is not certified")
    print('Initial velocity ratio', I(lo,hi))
    print('Turnaround radius',a,'period',2*t)
    print('Verified the sign change, regular flow and strict instability.')
