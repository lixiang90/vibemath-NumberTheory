"""Integer enclosures for the two cuts, two strips, and the fixed-line sieve.

Run python -B joint_bounds.py. The density routine builds on the preceding
cut certificate. No floating point or external packages are used.
"""
N = 10**6
S = 10**14
START, END = 110000, N//3
M = S*N


def density(i):
    # f(x) = 2 atanh((1-3x)/(1-x))/(x(1-x)), x=i/N.
    # The atanh series has positive terms. Use floors below, ceilings above.
    a, b = N-3*i, N-i
    assert 0 <= a < b and 4*a*a < 3*b*b
    v, V = S*a//b, (S*a+b-1)//b
    lo = hi = 0
    aa, bb = a*a, b*b
    for k in range(1, 73, 2):
        lo += v//k
        hi += (V+k-1)//k
        v = v*aa//bb
        V = (V*aa+bb-1)//bb
    # Bound the tail by its first numerator times 4.
    den = i*(N-i)
    return 2*lo*N*N//den, (2*(hi+4*V)*N*N+den-1)//den


def tables():
    # Integral C(i/N) in units 1/M. f is decreasing on (0,1/3].
    # The last partial cell is between zero and a full cell.
    L, H = [0]*(END+1), [0]*(END+1)
    right, H[END] = density(END)
    for i in range(END-1, START-1, -1):
        left, upper = density(i)
        L[i] = L[i+1]+right
        H[i] = H[i+1]+upper
        right = left
    return L, H



def enclose(t, L, H):
    a, b = t//2, t-START
    assert H[t-a]-L[a] < M < L[t-b]-H[b]
    x, y = a, b
    while x+1 < y:
        mid = (x+y)//2
        if H[t-mid]-L[mid] < M:
            x = mid
        else:
            y = mid
    a = x
    while x+1 < b:
        mid = (x+b)//2
        if L[t-mid]-H[mid] > M:
            b = mid
        else:
            x = mid
    assert H[t-a]-L[a] < M < L[t-b]-H[b]
    print("t and w bracket in millionths", t, a, b)
    return a, b


def cut_bounds(t, ab, L, H):
    a, b = ab
    assert START <= t-b <= t-a < a <= b <= END
    # Left and right x endpoints bound the integral in y.
    lo = 2*M*L[b]+sum((L[i]-L[i+1])*(L[t-i]-L[a]) for i in range(t-a, a))
    hi = 2*M*H[a]+sum((H[i]-H[i+1])*(H[t-i-1]-H[b]) for i in range(t-b, b))
    assert lo <= hi
    return lo, hi


def report(name, interval):
    lo, hi = interval
    a = lo*10**6//M**2
    b = -((-hi*10**6)//M**2)
    print(name, "millionths", a, b)
    return a, b


def geometry():
    t, v, u = 325000, 329200, 330000
    L, H = tables()
    w, z = enclose(t, L, H), enclose(u, L, H)
    ht, hu = cut_bounds(t, w, L, H), cut_bounds(u, z, L, H)
    kv, kt = cut_bounds(v, w, L, H), cut_bounds(t, z, L, H)
    assert w == (207850, 207852) and z == (211578, 211580)
    assert H[w[0]]*1000 < 355*M
    assert report("H(.325)", ht) == (1039902, 1039983)
    assert report("H(.330)", hu) == (990364, 990442)
    assert report("K(.3292,w(.325))", kv) == (999632, 999709)
    assert report("K(.325,w(.330))", kt) == (1041991, 1042074)
    first = report("strip .325 to .3292", (ht[0]-kv[1], ht[1]-kv[0]))
    second = report("strip .325 to .330", (kt[0]-hu[1], kt[1]-hu[0]))
    assert first == (40193, 40351) and second == (51549, 51709)


def ceil_ratio(a, b):
    return (a+b-1)//b


def tail():
    # b_j(u) = int_j^u b_{j-1}(v-1)/(v-1) dv, upper sums up to 6.4.
    step = 5000
    last = 64*step//10
    prev = [0]*step+[S]*(last-step+1)
    total = 0
    for j in range(2, 7):
        out = [0]*(last+1)
        for i in range(j*step+1, last+1):
            out[i] = out[i-1]+ceil_ratio(prev[i-step], i-1-step)
        prev = out
        if j >= 4:
            total += out[last]
    print("tail at 6.4, upper in millionths", ceil_ratio(total*10**6, S))
    assert total*1000 < 115*S


def fixed_line():
    from fractions import Fraction as F

    def log_lower(a, b):
        assert a > b > 0
        u = F(a-b, a+b)
        return 2*sum(u**j/j for j in range(1, 22, 2))

    tail()
    assert 2*log_lower(141, 120)/F(261, 1000) > F(123, 100)
    assert log_lower(5844, 2078)/F(793, 1000) > F(130, 100)
    assert F(20000, 2922) < F(685, 100)
    assert F(763, 120) < F(64, 10)
    box = log_lower(2078, 2070)*log_lower(119, 118)*log_lower(120, 119)
    gap = F(123, 100)*F(130, 100)-F(685, 100)*F(115, 761)
    print("box and final lower bounds in trillionths",
          int(box*10**12), int(box*gap*10**12))
    assert gap > F(56, 100) and box > F(272, 10**9)
    assert box*gap > F(15, 10**8)


def endpoint():
    from fractions import Fraction as F
    from math import factorial as fac
    coefficient = F(3**5*3**5, fac(3)*fac(3)*fac(4))
    assert coefficient == F(81, 2)**2/24 == F(2187, 32)
    d = F(1, 1000)
    lower = (6/(1+6*d)+3)/F(2, 9)
    upper = (6+3/(1-3*d))/((F(1, 3)-d)*(F(2, 3)+d))
    assert upper*d*d/2 < 1
    assert 67 < lower**2/24 < coefficient < upper**2/24 < 69
    print("endpoint quartic coefficient", coefficient)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    fixed_line()
    endpoint()
    geometry()
