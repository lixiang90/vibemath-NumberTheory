"""An exact lower bound for the three-cycle construction.

Run python -B omega_joint.py. No external packages or web requests.
The last test builds actual discrete weights. It is not used in the limit proof.
"""
from fractions import Fraction as F
from collections import defaultdict

T = F(41, 200)
A, B = F(15053, 100000), F(15054, 100000)


def g(x):
    p = (T-x)*(1-x-T)
    return (1-x)*p/(T*(1-T)+p)


def log_floor(a):
    # Lower polynomial for log(a), a >= 1.
    assert a >= 1
    v = (a-1)/(a+1)
    u = v
    ans = F()
    for k in range(1, 18, 2):
        ans += 2*u/k
        u *= v*v
    return ans


def lower(l, r, increasing=False, n=512):
    """Outward box bound, truncating each box downward separately."""
    step = (r-l)/n
    total, scale = 0, 10**14
    for i in range(n):
        x = l+i*step
        y = x+step
        ratio = (A*(1-T)/((T-x)*(1-x-A)) if increasing
                 else (1-y-T)/T)
        c = min(max(F(1, 2), x), y)
        total += (scale*step*log_floor(ratio)) // (c*(1-c))
    return F(total, scale)


def bound():
    assert g(A) > A and g(B) < B
    m0 = lower(T, 1-2*T)/3
    mhi = lower(B, T)
    mlo = lower(T-A, A, True)/2
    m = m0 + mhi + mlo
    print("lower bounds", *(float(x) for x in (m0, mhi, mlo, m)))
    assert m > F(101, 100)
    return m


def upper_mass(t, lo, hi, n=512):
    def fixed(x):
        p = (t-x)*(1-x-t)
        return (1-x)*p/(t*(1-t)+p)
    assert fixed(lo)>lo and fixed(hi)<hi

    def upper(l, r, increasing=False):
        step = (r-l)/n
        total, scale = 0, 10**14
        for i in range(n):
            x = l+i*step
            y = x+step
            a = hi*(1-t)/((t-y)*(1-y-hi)) if increasing else (1-x-t)/t
            v = (a-1)/(a+1)
            log_hi = log_floor(a) + 2*v**19/(19*(1-v*v))
            cost = scale*step*log_hi/min(x*(1-x), y*(1-y))
            total += -((-cost)//1)
        return F(total, scale)

    no_marks = upper(t, 1-2*t)/3
    total = no_marks+upper(lo, t)+upper(t-hi, hi, True)/2
    print("upper bounds", float(t), float(no_marks), float(total))
    return no_marks, total


def discrete(N):
    # Number of allowed queries is m-1. The measure here is N times probability.
    m = (T*N).__floor__()
    assert m >= 2 and 3*m < N
    one, load = defaultdict(F), defaultdict(F)
    zero, pairs = F(), []
    for x in range(1, N-1):
        for y in range(x, (N-x)//2+1):
            z = N-x-y
            factor = 6 if x == z else (2 if x == y or y == z else 1)
            w = F(N, factor*x*y*z)
            if x >= m:
                zero += w
            elif y >= m:
                one[x] += w
            elif x+y >= m and F(x, N) <= g(F(y, N)):
                # Here x <= y. For y below the fixed point, x <= g(y)
                # is automatic. Count equal small cycles twice.
                pairs.append((x, y, w))
                load[x] += w
                load[y] += w
    # Cap both incident loads locally. A single global minimum would
    # produce a boundary error that persists on the first lattice row.
    caps = {x: min(F(1), one[x]/v) for x, v in load.items() if v}
    two = F()
    load.clear()
    for x, y, w in pairs:
        amt = min(caps[x], caps[y])*w
        two += amt
        load[x] += amt
        load[y] += amt
    positive = F()
    for x, w in one.items():
        f = load[x]/w
        assert 0 <= f <= 1 and f*w == load[x]
        positive += f*w
    assert positive == 2*two
    mass = zero + positive - two
    assert mass >= 1
    print("N, queries, unnormalized mass, least cap",
          N, m-1, float(mass), float(min(caps.values())))
    return mass


if __name__ == "__main__":
    bound()
    assert upper_mass(T, A, B)[0] < F(38, 100)
    assert upper_mass(F(21,100), F(15274,100000), F(15275,100000))[1] < F(98,100)
    for size in (200, 400, 800):
        discrete(size)
