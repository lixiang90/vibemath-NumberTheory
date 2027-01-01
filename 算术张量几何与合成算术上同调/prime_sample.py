"""Transparent finite diagnostics. Neither an asymptotic test nor a bound."""
from array import array
from math import floor, fsum, gcd, isclose, log, prod

MAX_X = 150000
N = 4*MAX_X
spf = array("I", range(N+1))
for p in range(2, N+1):
    if spf[p] == p:
        for j in range(p*p, N+1, p):
            if spf[j] == j:
                spf[j] = p

mu = array("b", [0, 1])
phi = array("I", [0, 1])
for j in range(2, N+1):
    p, v = spf[j], j//spf[j]
    mu.append(0 if v % p == 0 else -mu[v])
    phi.append(phi[v]*(p if v % p == 0 else p-1))

base = 2*prod(1-1/(p-1)**2 for p in range(3, N+1, 2) if spf[p] == p)


def support(n):
    P = []
    while n > 1:
        p = spf[n]
        P.append(p)
        while n % p == 0:
            n //= p
    return P


def squarefree_divisors(P):
    ds = [1]
    for p in P:
        ds.extend([d*p for d in ds])
    return ds


def sample(x, h, sign):
    # w=n runs over (x,2x], u=h+sign*n is the prime end.
    T = 4*x
    L = log(T)
    Z = x*base*prod((p-1)/(p-2) for p in support(abs(h)) if p > 2)
    actual = array("d", [0.0])*(T+1)
    removed = array("d", [0.0])*(T+1)
    singleton = {}
    tot = full = pairs = repeated = err = 0.0
    low, high = 0.49975, 0.50025
    layers = [0.0]*12
    count = [0]*12
    for w in range(x+1, 2*x+1):
        u = h + sign*w
        assert x/2 <= u <= 5*x/2
        if spf[u] != u:
            continue
        t = log(u)
        tot += t
        for q in range(u, T+1, u):
            removed[q] += t
        if h % u == 0:
            singleton[u] = t
        P = support(w)
        D = squarefree_divisors(P)
        for q in D:
            actual[q] += t
        rad = prod(P)
        s = log(rad)
        cut = lambda a: fsum(mu[q]*max(0, a*s-log(q)) for q in D)
        lm = log(P[0]) if len(P) == 1 else 0
        full += lm*t
        if spf[w] == w:
            pairs += lm*t
        E = 2*cut(0.5)-lm
        U = cut(low)+cut(high)-lm
        O = cut(high)-cut(low)-(high-low)*lm
        k = len(P)
        if k % 2:
            err = max(err, abs(E), abs(U))
        else:
            err = max(err, abs(O))
            count[k] += 1
            layers[k] += E*t
            if w != rad:
                repeated += E*t
            if k == 4:
                assert E < 1e-11
    assert err < 1e-11
    prefix = integral = ref = direct = 0.0
    peak = [0.0]*(floor(L)+1)
    for q in range(1, T+1):
        if mu[q]:
            b = gcd(q, h)
            avg = ((tot-removed[q]) if b == 1 else singleton.get(b, 0))/phi[q//b]
            val = mu[q]*(actual[q]-avg)
            if x == 1024:
                primes = [p for p in range(h+sign*(x+1), h+sign*2*x+sign, sign)
                          if spf[p] == p]
                real = fsum(log(p)*((p-h) % q == 0) for p in primes)
                mean = fsum(log(p) for p in primes if gcd(q, p) == b)/phi[q//b]
                assert isclose(real, actual[q], abs_tol=2e-9)
                assert isclose(mean, avg, abs_tol=2e-9)
            prefix += val
            ref += mu[q]*avg*log(T/q)
            direct += val*log(T/q)
        # The prefix after q is constant on [q,q+1).
        i = floor(log(q))
        peak[i] = max(peak[i], abs(prefix))
        if q < T:
            integral += prefix*log((q+1)/q)
            j = floor(log(q+1))
            if j != i:
                peak[j] = max(peak[j], abs(prefix))
    assert abs(direct-integral)/Z < 1e-10
    assert abs(direct+ref-full)/Z < 1e-10
    high_even = sum(layers[6:])
    data = (pairs, layers[2], layers[4], high_even, repeated,
            sum(layers)+pairs-2*Z, direct, fsum(t*t for t in peak)/Z)
    print(x, h, sign, *("%.7f" % (v/Z) for v in data), "k6+", sum(count[6:]))


if __name__ == "__main__":
    assert __debug__, "Please run with assertions enabled."
    print("singular product cutoff", N, "base %.10f" % base)
    print("x h sign P E2 E4 E6+ repeated residual integral peak2 count6+")
    for x in (1024, 20000, MAX_X):
        for h, sign in [(2, 1), (3*x, -1)]:
            sample(x, h, sign)
    sample(MAX_X, -30, 1)
    sample(MAX_X, 3*MAX_X+210, -1)
