"""Integer checks for the two-margin replacement on actual addition graphs.
Run python -B omega_exchange.py alongside omega_volume.py.
No external packages. The numerical examples are not limit estimates.
"""
from array import array
from collections import defaultdict, Counter, deque
from math import isqrt, gcd
from omega_volume import volumes, total, Q, decimal


def integral_bounds():
    for a in (14, 15):
        table = volumes((a,), N=100)
        masses = [total(table, lambda u: sum(u) in ks)
                  for ks in ((3,), (5,), (3, 5))]
        print("a/100", a, "3, 5, both", [(decimal(l), decimal(h, up=True))
                                         for l, h in masses])
        if a == 14:
            assert masses[0][1]*1000 < 996*Q
            assert masses[-1][0]*1000 > 1005*Q
        else:
            assert masses[-1][1]*1000 < 872*Q


    restricted = volumes((14, 28), N=100)
    lo, hi = total(restricted, lambda u: sum(u) in (3, 5) and u[-1] > 0)
    assert 999487*Q < 10**6*lo <= 10**6*hi < 999488*Q
    print("largest prime at least X**0.28", decimal(lo), decimal(hi, up=True))


def tier_certificate():
    # A range stores only a capacity. Each flow unit is 10^-12.
    c = {67: (0, 0)}
    for i in range(12, 67):
        c[i] = total(volumes((i,), N=200), lambda u: sum(u) == 3)
    v = {i: (c[i][0]-c[i+1][1])*10**6//Q for i in range(12, 67)}
    assert all(x > 0 for x in v.values())
    rows = {i: range(x*10**6) for i, x in v.items()}
    cap = {(i,j): range(x*y) for i, x in v.items()
           for j, y in v.items() if i+j >= 65}
    flow, amounts = pairing(rows, rows, cap, 10**13)
    assert flow == sum(amounts.values()) > 1014*10**9
    for i in rows:
        assert sum(a for (u,w), a in amounts.items() if i == u) <= len(rows[i])
        assert sum(a for (u,w), a in amounts.items() if i == w) <= len(rows[i])
    assert all(0 <= a <= len(cap[e]) for e, a in amounts.items())
    print("tier flow / 10**12", flow)

    # Upper bound at exponent 0.33. Two high vertex classes and the
    # remaining triangular low-low edge region. The density is decreasing.
    from fractions import Fraction as F
    S, n = 10**14, 600
    step = F(9, 100*n)
    arr = []
    for i in range(n):
        x = F(12,100)+step*i
        z = (1-2*x)/x
        y = (z-1)/(z+1)
        upper = 2*sum(y**j/j for j in range(1, 54, 2))+2*y**55/(55*(1-y*y))
        val = S*step*upper/(x*(1-x))
        arr.append(-((-val)//1))
    tri = sum(u*sum(arr[n-1-i:]) for i, u in enumerate(arr))
    cut = 2*F(c[42][1], Q)+F(tri, S*S)
    print("upper cut", float(cut))
    assert cut < F(995, 1000)


def smallest(limit):
    sp = array("I", range(limit+1))
    for p in range(2, isqrt(limit)+1):
        if sp[p] == p:
            for j in range(p*p, limit+1, p):
                if sp[j] == j:
                    sp[j] = p
    return sp


def classify(u, sp, cut):
    if sp[u] == u:
        return 1
    if sp[u] < cut:
        return 0
    v, k, prev = u, 0, 0
    while v > 1:
        p = sp[v]
        if prev == p:
            return 0
        k += 1
        prev = p
        v //= p
    return u//prev if k in (3, 5) else 0


def pairing(rows, cols, edges, cap):
    # Residual graph, row IDs positive, column IDs negative.
    src, dst = 0, None
    g = defaultdict(dict)

    def add(i, j, w):
        g[i][j] = w
        g[j][i] = 0

    for i, xs in rows.items():
        add(src, i, len(xs))
    for j, xs in cols.items():
        add(-j, dst, len(xs))
    for (i, j), xs in edges.items():
        if i in rows and j in cols:
            add(i, -j, len(xs))

    flow = 0
    while flow < cap:
        prev = {src: src}
        todo = deque([src])
        while todo and dst not in prev:
            u = todo.popleft()
            for v, amount in g[u].items():
                if amount and v not in prev:
                    prev[v] = u
                    todo.append(v)
        if dst not in prev:
            break
        v, step = dst, cap-flow
        while v != src:
            step = min(step, g[prev[v]][v])
            v = prev[v]
        v = dst
        while v != src:
            u = prev[v]
            g[u][v] -= step
            g[v][u] += step
            v = u
        flow += step
    return flow, {(i, j): g[-j].get(i, 0) for i, j in edges}


def witness(X, h, sigma, sp):
    cut = 2
    while cut**50 < X**7:
        cut += 1
    rows, cols, both = (defaultdict(list) for _ in range(3))
    primes = []
    for n in range(2*X//5+1, 3*X//5+1):
        m = h+sigma*n
        if gcd(n*m, h) != 1:
            continue
        i, j = classify(n, sp, cut), classify(m, sp, cut)
        if not i or not j:
            continue
        if i == j == 1:
            primes.append(n)
        elif j == 1:
            rows[i].append(n)
        elif i == 1:
            cols[j].append(n)
        else:
            both[i, j].append(n)
    flow, counts = pairing(rows, cols, both, len(primes))
    delta = {}
    for (i, j), count in counts.items():
        for k in range(count):
            pp, tt = primes.pop(), both[i, j].pop()
            tp, pt = rows[i].pop(), cols[j].pop()
            delta.update({pp: -1, tt: -1, tp: 1, pt: 1})
    assert len(delta) == 4*flow
    left, right, mixed = Counter(), Counter(), Counter()
    for n, change in delta.items():
        m = h+sigma*n
        i, j = classify(n, sp, cut), classify(m, sp, cut)
        assert i and j and n//i == max_factor(n, sp) and m//j == max_factor(m, sp)
        left[i] += change
        right[j] += change
        for d in range(1, cut*cut):
            if n % d == 0:
                for e in range(1, (cut*cut-1)//d+1):
                    if m % e == 0 and (d*e)**25 < X**7:
                        mixed[d, e] += change
    assert all(not any(c.values()) for c in (left, right, mixed))
    print("X,h,initial,removed,left", X, h, flow+len(primes), flow, len(primes))
    if delta:
        print("first block", list(delta.items())[:4])
    return flow, len(primes)


def max_factor(v, sp):
    while v > 1:
        k = sp[v]
        v //= k
    return k


if __name__ == "__main__":
    integral_bounds()
    tier_certificate()
    sp = smallest(2**19)
    for X in (2**14, 2**17, 2**19):
        for h, sigma in ((2, 1), (X, -1)):
            witness(X, h, sigma, sp)
