"""Small deterministic checks for the joint intersections. No dependencies."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, lcm, prod

X = 540_000
CASES = [
    (2, 1, (54011, 57407, 461321, 478157)),
    (X, -1, (54059, 54383, 484687, 322409)),
]


@lru_cache(None)
def factors(n):
    assert n > 0
    p, out = 2, []
    while p*p <= n:
        while n % p == 0:
            out.append(p)
            n //= p
        p += 1
    if n > 1:
        out.append(n)
    return tuple(out)


def divisors(n):
    return [prod(p**j for (p, _), j in zip(c.items(), exps))
            for c in (Counter(factors(n)),)
            for exps in product(*(range(k+1) for k in c.values()))]


def mu(n):
    f = factors(n)
    return 0 if len(f) != len(set(f)) else (-1)**len(f)


def D(n):
    return Q(len(divisors(n))-2, 6)


def primary(n, p):
    return int(n % p == 0)*(1-sum(n % r == 0 for r in range(2, p)
                                    if factors(r) == (r,)))


def corners(h, sign, points):
    pairs = [(n, h+sign*n) for n in points]
    assert len(set(points)) == 4
    changes = (-1, -1, 1, 1)
    b, d = [u//factors(u)[-1] for u in pairs[1]]
    assert b > 1 and d > 1
    assert [(n//factors(n)[-1], m//factors(m)[-1]) for n, m in pairs] == [
        (1, 1), (b, d), (b, 1), (1, d)]
    old, joint = Counter(), Counter()
    net = 0
    for (n, m), change in zip(pairs, changes):
        assert gcd(n*m, h) == 1
        for u in (n, m):
            assert X//10 <= u < 9*X//10
            f = factors(u)
            assert len(f) in (1, 3) and len(set(f)) == len(f)
            assert f[-1]**40 >= X**13
        for l in divisors(n):
            for r in divisors(m):
                if (l*r)**40 < X**13:
                    old[l, r] += change
        for p, q in ((7, 11), (11, 7)):
            joint[p, q] += change*primary(n, p)*primary(m, q)
        net += change*D(n)*D(m)
    x, y = (factors(u)[0] for u in pairs[1])
    assert {x, y} == {7, 11}
    assert (x*y)**40 >= X**13 and (x*y)**100 < X**33
    assert max(x, y)**1000 < X**211
    assert not any(old.values()) and net == -1
    assert joint[x, y] == -1 and joint[y, x] == 0
    print("corners", h, sign, "labels", b, d, "mark", x, y)
    return joint


def local(h, p):
    # Sum by min(i,j)=b: each min contributes p^(-b)*(1+2/(p-1)).
    T = (1+Q(2, p-1))*sum(Q(1, p**b) for b in range(factors(h).count(p)+1))
    return 1-(1-Q(1 if h % p == 0 else 2, p))/T


def selberg(h, R):
    g = {p: local(h, p) for p in range(2, R+1) if factors(p) == (p,)}
    def mult(d):
        return prod((g[p] for p in factors(d)), start=Q(1))
    H = {d: prod((g[p]/(1-g[p]) for p in factors(d)), start=Q(1))
         for d in range(1, R+1) if mu(d)}
    G = sum(H.values())
    lam = {a: mu(a)/G * prod(1/(1-g[p]) for p in factors(a))
           *sum(v for d, v in H.items() if a*d <= R and gcd(a, d) == 1)
           for a in H}
    assert lam[1] == 1 and all(abs(w) <= 1 for w in lam.values())
    assert sum(x*y*mult(lcm(a, b)) for a, x in lam.items()
               for b, y in lam.items()) == 1/G
    return lam


def V(t, lam):
    return sum(w for a, w in lam.items() if t % a == 0)**2


def expanded(h, lam):
    terms = Counter()
    for a, x in lam.items():
        for b, y in lam.items():
            k = lcm(a, b)
            for u in divisors(k):
                v = k//u
                if gcd(v, h) == 1:
                    terms[u, v] += x*y
    return {key: v for key, v in terms.items() if v}


def crt(L, H, h, sign, d, e):
    # half-open [L,H), count, then density integrated over the real interval
    g = gcd(d, e)
    if h % g or L >= H:
        return 0, Q(0)
    mod = e//g
    u = ((-sign*(h//g))*pow(d//g, -1, mod)) % mod
    a, q = u*d, d*mod
    count = (H-1-a)//q-(L-1-a)//q
    return count, Q(H-L, q)


def mark_check(h, sign):
    # Auxiliary R=5 tests the finite identities, not an asymptotic estimate.
    lam = selberg(h, 5)
    terms = expanded(h, lam)
    L, H = X//10, 9*X//10
    for p, q in ((7, 11), (11, 7)):
        exact = [Q(0), Q(0)]
        via = [Q(0), Q(0)]
        base = [Q(0), Q(0)]
        for n in range(L+(-L) % p, H, p):
            m = h+sign*n
            if m % q:
                continue
            val = V(n*m, lam)
            exact[0] += val
            exact[1] += val*primary(n, p)*primary(m, q)
        for i in range(2):
            r1 = [1]+([r for r in range(2, p) if factors(r) == (r,)] if i else [])
            r2 = [1]+([r for r in range(2, q) if factors(r) == (r,)] if i else [])
            for r, s in product(r1, r2):
                for (u, v), weight in terms.items():
                    count, expected = crt(L, H, h, sign, lcm(u, p*r), lcm(v, q*s))
                    coefficient = weight*mu(r)*mu(s)
                    via[i] += coefficient*count
                    base[i] += coefficient*expected
        assert via == exact
        print("direct = CRT", h, p, q, *(str(x) for x in via),
              "finite baselines", *(str(x) for x in base))


def hyperbola(h, sign, L, H, R):
    lam = selberg(abs(h), R)
    terms = expanded(h, lam)
    stop = max(H, h+sign*L, h+sign*H)
    direct = square_fix = Q(0)
    for n in range(L, H):
        m = h+sign*n
        v = V(n*m, lam)
        assert v == sum(w for (a, b), w in terms.items() if n % a == m % b == 0)
        direct += v*D(n)*D(m)
        x, y = (Q(int(isqrt(t)**2 == t), 6) for t in (n, m))
        square_fix += v*(x*D(m)+y*D(n)+x*y)
    exact = model = Q(0)
    for d, e in product(range(2, isqrt(stop)+1), repeat=2):
        if h % gcd(d, e):
            continue
        left, right = max(L, d*d), H
        if sign == 1:
            left = max(left, e*e-h)
        else:
            right = min(right, h-e*e+1)
        if left >= right:
            continue
        # (1) uses real lengths. Here use the exact integer endpoints for
        # counting, but the unshifted real endpoints for its comparison.
        end = min(H, h-e*e) if sign == -1 else H
        mean = Q(0)
        for (u, v), w in terms.items():
            f, g = lcm(d, u), lcm(e, v)
            exact += w*crt(left, right, h, sign, f, g)[0]/9
            mean += w*crt(left, end, h, sign, f, g)[1]
        model += mean/9
        local_mean = sum(
            x*y*prod(Q(1) if d*e % p == 0 else Q(1 if h % p == 0 else 2, p)
                     for p in factors(lcm(a, b)))
            for a, x in lam.items() for b, y in lam.items())
        assert mean == local_mean*Q(max(end-left, 0), lcm(d, e))
    assert exact-square_fix == direct
    print("hyperbola", h, sign, "exact", direct, "baseline", model)


def near_endpoint():
    scale, h = 10**8, 168222180
    points = (84111113, 89653897, 87320173, 83484563)
    labels, changes, dense, loss = [], (-1, -1, 1, 1), Counter(), 0
    for n, change in zip(points, changes):
        m = h-n
        assert gcd(n*m, h) == 1
        for u in (n, m):
            assert scale//10 < u < 9*scale//10
            assert len(factors(u)) in (1, 3)
            assert len(factors(u)) == len(set(factors(u)))
        labels.append((n//factors(n)[-1], m//factors(m)[-1]))
        for u, v in product(divisors(n), divisors(m)):
            if (u*v)**40 < scale**13 or (min(u, v) > 1 and (u*v)**500 < scale**329):
                dense[u, v] += change
        loss += change*D(n)*D(m)
    b, d = 439*443, 421*431
    assert labels == [(1, 1), (b, d), (b, 1), (1, d)]
    assert not any(dense.values()) and loss == -1
    assert (439*421)**500 >= scale**329 and (439*421)**1000 < scale**659
    print("missed at .658, caught at .659", b, d, loss)


def flow_check():
    edges = list(product(range(2), repeat=2))
    Fsets = [frozenset(e for i, e in enumerate(edges) if (mask >> i) & 1)
             for mask in range(16)]
    tests = 0
    for allowed in Fsets:
        for caps in product(range(3), repeat=4):
            feasible = [S for S in Fsets if S <= allowed and all(
                sum(e[i] == j for e in S) <= caps[2*i+j] for i, j in edges)]
            flow = max(map(len, feasible))
            cuts = []
            for flags in product(range(2), repeat=4):
                # 1 = source side
                n = sum(caps[j]*(1-flags[j])+caps[2+j]*flags[2+j] for j in range(2))
                middle = {e for e in allowed if flags[e[0]] and not flags[2+e[1]]}
                cuts.append((n+len(middle), n, middle))
            assert flow == min(c[0] for c in cuts)
            masks = [D for D in Fsets if D <= allowed]
            for z in range(1, flow+1):
                losses = {D: min(len(S & D) for S in feasible if len(S) == z)
                          for D in masks}
                least = min(len(D) for D in masks if losses[D] > 0)
                assert least == min(K for K, n, _ in cuts if n < z)-z+1
                for K, _, middle in cuts:
                    for D, value in losses.items():
                        if D <= middle:
                            assert max(0, z+len(D)-K) <= value <= max(0, z+len(D)-flow)
                            tests += 1
    print("cut-loss inequalities", tests)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions required")
    corners(*CASES[0])
    h, sign, points = CASES[1]
    forward = corners(h, sign, points)
    a, b, c, d = points
    mirror = (h-a, h-b, h-d, h-c)
    assert len(set(points+mirror)) == 8
    backward = corners(h, sign, mirror)
    forward.subtract(backward)
    assert sum(forward.values()) == 0 and sum(map(abs, forward.values())) == 2
    print("signed net", sorted(forward.items()))
    for h, sign, points in CASES:
        mark_check(h, sign)
    for args in [(2, 1, 17, 274), (-12, 1, 21, 202), (310, -1, 13, 300)]:
        hyperbola(*args, R=6)
    near_endpoint()
    flow_check()
    print("all finite checks passed")
