"""Outward-rounded integer intervals. No binary floats in the calculations."""
from fractions import Fraction as Q
from math import comb

S = 10**210


class I:
    def __init__(self, a, b):
        assert a <= b
        self.a, self.b = a, b

    def __neg__(self):
        return I(-self.b, -self.a)

    def __add__(self, other):
        other = iv(other)
        return I(self.a+other.a,self.b+other.b)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        other = iv(other)
        v = [x*y for x in (self.a,self.b) for y in (other.a,other.b)]
        return I(min(v)//S,-((-max(v))//S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = iv(other)
        assert other.a > 0
        return self * I(S*S//other.b,-((-S*S)//other.a))

    def __rtruediv__(self, other):
        return iv(other) / self

    def __pow__(self, n):
        assert n >= 0
        if n == 0:
            return iv(1)
        h = self**(n//2)
        return h*h if n%2==0 else h*h*self

    def widen(self, e):
        z = abs(iv(e).b)
        return I(self.a-z,self.b+z)

    def zero(self, digits=18):
        assert self.a <= 0 <= self.b and (self.b-self.a)*10**digits < S

    def integers(self):
        return list(range(-((-self.a)//S),self.b//S+1))

    def out(self, scale=10**8):
        return (self.a*scale//S,-((-self.b*scale)//S))


def iv(a):
    if isinstance(a,I):
        return a
    x = Q(a)*S
    return I(x.__floor__(),x.__ceil__())


def root(poly):
    lo,hi = 0,S
    assert poly(lo)<0<poly(hi)
    while hi-lo>1:
        m = (lo+hi)//2
        if poly(m)<0:
            lo = m
        else:
            hi = m
    return I(lo,hi)


def log(x):
    x = iv(x)
    assert x.a > 0
    if 2*x.a < S:
        return log(2*x) - log(2)
    if x.b > 2*S:
        return log(x/2) + log(2)
    z = (x-1)/(x+1)
    assert 2*max(abs(z.a),abs(z.b))<=S
    k = 90
    value = sum(2*z**(2*j+1)/(2*j+1) for j in range(k))
    return value.widen(Q(4,2**(2*k+1)))


def atan_inv(d, n=62):
    return iv(sum(Q((-1)**j,(2*j+1)*d**(2*j+1)) for j in range(n))).widen(
        Q(1,(2*n+1)*d**(2*n+1)))


def li(x, n, count=225):
    x = iv(x)
    assert 4*max(abs(x.a),abs(x.b)) <= 3*S
    # Horner with the geometric tail bound.
    v = iv(0)
    for j in range(count,0,-1):
        v = x*(v+Q(1,j**n))
    return v.widen(4*Q(3,4)**(count+1)/(count+1)**n)


def zeta3():
    # Euler's transform of eta(3), using
    # 1/(k+1)^3 = integral_0^1 x^k log(x)^2 dx/2.
    # The j-th inner difference integrates (1-x)^j and lies in [0,1].
    n = 95
    value = sum(sum(Q((-1)**k*comb(j,k),(k+1)**3)
                    for k in range(j+1))/2**(j+1) for j in range(n))
    return (iv(value).widen(Q(1,2**n)))*4/3


def p3(re, norm):
    # Re(z), norm=|z|^2. Recurrence for Re(z^k) uses no square roots.
    assert 25*norm.b <= 18*S
    l = log(norm)/2
    p, q = iv(1), re
    f = [iv(0) for _ in range(3)]
    n = 230
    for k in range(1,n+1):
        for j in range(3):
            f[j] += q/k**(j+1)
        p,q = q,2*re*q-norm*p
    f = [v.widen(7*Q(17,20)**(n+1)/(n+1)**(j+1)) for j,v in enumerate(f)]
    return f[2]-l*f[1]+l*l*f[0]/3


def main():
    if not __debug__:
        raise SystemExit("keep assertions enabled")
    pi = 16*atan_inv(5)-4*atan_inv(239)
    a = pi*pi
    b = log(2)
    g = root(lambda n:n*n+n*S-S*S)
    l = -log(g)
    h = li(Q(1,2),2)
    # Four interior values and the real parts after inversion.
    checks = [h-(a/12-b*b/2),
              li(g,2)-(a/10-l*l),
              li(g*g,2)-(a/15-l*l),
              li(-g,2)-(-a/15+l*l/2),
              a/3-b*b/2-h-a/4,
              -a/6-l*l/2-li(-g,2)-(-a/10-l*l),
              a/3-l*l/2-li(g,2)-(7*a/30+l*l/2),
              a/3-2*l*l-li(g*g,2)-(4*a/15-l*l)]
    for t in checks:
        t.zero()
    # Reflections for z=1/3, eta(3)=3*zeta(3)/4 for x=-1.
    z = iv(Q(1,3))
    value = li(z,2)+li(1-z,2)+log(z)*log(1-z)
    assert (-48*value/(4*a)).integers()==[-2]
    value3 = li(Q(1,2),3)-7*zeta3()/8+a*b/12-b**3/6
    value3.zero()
    assert (96*value3/(8*pi**3)).integers()==[0]
    print("dilog real-part intervals", len(checks), "integer recoveries -2,0")
    # t^3 + t - 1 = 0. Other roots beta have Re=-t/2, |beta|^2=1/t.
    # For the two outer arguments use P3(z)=P3(1/z).
    t = root(lambda n:n**3+n*S*S-S**3)
    u = 1-t
    x = 3*p3(t,t*t)+p3(u,u*u)
    y = 3*p3(-t*t/2,t)+p3((1+t/2)*t**3,t**3)
    assert x.a > y.b
    det = zeta3()*(x-y)
    assert det.a>0
    print("Phi3(real), Phi3(complex), positive determinant; units 1e-8",
          x.out(),y.out(),det.out())
    # The golden conjugates are evaluated by inversion.
    dg = p3(g,g*g)
    eg = p3(g*g,g**4)
    dm = p3(-g,g*g)
    assert dg.a>0 and eg.a>0 and dm.b<0 and (eg*(dg-dm)).a>0
    print("golden determinant; units 1e-8", (eg*(dg-dm)).out())


if __name__=="__main__":
    main()
