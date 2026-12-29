"""Integer checks of the positive sieve and of the signed tensor identity.
Only Python standard library needed. Do not disable assertions.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod


def verify_tensor():
    count = 0
    for p in (11, 17, 23):
        for j in range(1, 8):
            # Probability times p**j. At S include Delta = delta_1 - delta_0.
            for x in product((0, 1), repeat=j):
                base = prod(1 if t else p-1 for t in x)
                for k in range(2, j+1):
                    for S in combinations(range(j), k):
                        base += (-1)**(k-1)*(k-1)*prod(
                            (1 if v else -1) if i in S else (1 if v else p-1)
                            for i, v in enumerate(x))
                truth = (p-j if not any(x) else int(sum(x) == 1))*p**(j-1)
                assert truth == base
                count += 1
    print("tensor checks", count)


def poly(n, degree=4):
    val = sum((-1)**j*comb(n, j) for j in range(degree+1))
    assert val == (1 if n == 0 else comb(n-1, degree))
    assert val >= int(n == 0)
    return val


def experiment():
    # The top group Z**(1/2) < p <= Z with Z=37. Every p > 4H for H=2.
    ps = (11, 13, 17, 19, 23, 29, 31, 37)
    H = 2
    offsets = (-2, -1, 1, 2)
    g = prod(ps)
    j = len(offsets)
    dist = {(0,)*j: 1}
    for p in ps:
        nxt = defaultdict(int)
        for x, n in dist.items():
            nxt[x] += (p-j)*n
            for i in range(j):
                y = list(x)
                y[i] += 1
                nxt[tuple(y)] += n
        dist = nxt
    assert sum(dist.values()) == g
    pi = F(prod(p-1 for p in ps), g)
    W = [poly(n) for n in range(len(ps)+1)]
    mu = F(sum(n*W[x[0]] for x, n in dist.items()), g)
    assert mu > pi
    print("period", g, "states", len(dist), "mu", float(mu), "pi", float(pi))
    def moment(power, weights):
        return sum(n*prod((W[t]-mu)**p for t, p in zip(x, power))
                   for x, n in weights.items()) / g
    c = moment((1, 1, 0, 0), dist)
    d = moment((1, 1, 1, 1), dist)
    print("mixed", float(c), float(d))
    assert c != 0 and d != 0
    # Separate CRT check by direct enumeration for the first five primes.
    small = ps[:5]
    g0 = prod(small)
    hist = defaultdict(int)
    for a in range(g0):
        x = tuple(sum((a+d0) % p == 0 for p in small) for d0 in offsets)
        hist[x] += 1
    assert sum(hist.values()) == g0
    # Continue the count from this empirical histogram. Every final cell must agree.
    for p in ps[5:]:
        nxt = defaultdict(int)
        for x, n in hist.items():
            for a in range(p):
                y = tuple(t+int((a+b) % p == 0) for t, b in zip(x, offsets))
                nxt[y] += n
        hist = nxt
    assert hist == dist
    print("CRT period", g0, "all final cells agree")
    for n in range(2, 7, 2):
        raw = sum(t*(sum(W[v] for v in x)-j*mu)**n for x, t in hist.items())/g
        print("centered", n, float(raw))


if __name__ == "__main__":
    verify_tensor()
    experiment()
