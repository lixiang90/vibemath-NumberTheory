"""Exact trace laws including the mod-2 sign and a prime sample.

Python 3.11+, NumPy and verify_fields.py in the same directory.
Run python -B verify_types.py --limit 300000. No saved coefficients.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import numpy as np
from verify_fields import traces, valuation


def kind(d, ell):
    v, u = valuation(d, ell)
    if v % 2:
        return "R"
    if ell == 2:
        return {1: "S", 5: "I"}.get(u % 8, "R")
    return "S" if pow(u, (ell-1)//2, ell) == 1 else "I"


def finite(ell, n):
    # Matrix [[x,b],[c,t-x]] with prescribed trace t and determinant u.
    # Count every pair b,c directly, then vectorize over all x for each t.
    m = ell**n
    SL = m**3*(ell*ell-1)//(ell*ell)
    x = np.arange(m, dtype=np.int64)
    bc = np.outer(x, x) % m
    ways = np.bincount(bc.ravel(), minlength=m)
    evens = np.bincount(bc[::2, ::2].ravel(), minlength=m)
    sampled, signed = Counter(), Counter()
    size = Counter()
    for u in range(1, m):
        if not u % ell:
            continue
        k = u % 8 if ell == 2 else pow(u, (ell-1)//2, ell)
        size[k] += SL
        tab = (x*(x[:, None]-x)-u) % m
        total = ways[tab].sum(axis=1)
        assert sum(total) == SL
        if ell == 2:
            # For t even, identity mod 2 has b,c even and x odd.
            sign = total.copy()
            sign[::2] = 2*evens[tab[::2, 1::2]].sum(axis=1)-total[::2]
            assert np.all(sign[::2] == total[::2]-2*(SL//m))
            assert np.all(sign[1::2] == 2*(SL//m)//3)
            assert sum(sign) == 0
        for t, number in enumerate(total):
            d = t*t-4*u
            if ell == 2 and not t % 2:
                # delta=(t/2)^2-u, known modulo 2^n. Keep 3 unit bits.
                v = valuation(d//4, 2)[0] if d else n
                if v >= n-2:
                    assert k == 1
                    continue
            elif ell != 2 and d % m == 0:
                continue
            e = kind(d, ell)
            sampled[k, e] += int(number)
            if ell == 2:
                signed[k, e] += int(sign[t])
    print(f"GL2 mod {m}: {sum(size.values())} matrices by pair enumeration")
    if ell == 2:
        assert n % 2 == 0 and n >= 6
        expected = {1: (Q(1, 24), Q(125, 336), Q(197, 336), Q(37, 112)),
                    3: (Q(1, 4), Q(1, 2), Q(1, 4), Q(1, 4)),
                    5: (Q(1, 8), Q(7, 16), Q(7, 16), Q(5, 16))}
        expected[7] = expected[3]
        for k in (1, 3, 5, 7):
            S, I, R = (Q(sampled[k, e], size[k]) for e in "SIR")
            eps = Q(signed[k, "I"], size[k])
            assert not signed[k, "S"]
            if k == 1:
                j = (n-2)//2
                # Sum the omitted tail as geometric series.
                even = Q(1, 4**j)/(1-Q(1, 4))
                odd = even/2
                small = Q(1, 8**j)/(1-Q(1, 8))
                S += even/2
                I += even/2-small/6
                eps -= small/6
                R += even-small/2 + 2*odd-small/2
            assert (S, I, R, eps) == expected[k]
        print("All mod-8 conditional laws and signed laws agree, including tails")
    else:
        assert n >= 2
        for k in size:
            S, I, R = (Q(sampled[k, e], size[k]) for e in "SIR")
            j = 2 if k == 1 else 0
            k1, k2 = n//2, (n+1)//2
            # v(delta) odd = 2k+1, even = 2k. Keep terms >= n.
            R += j*(Q(1, ell**(2*k1+1))/(1-Q(1, ell**2))
                    - Q(1, ell**(3*k1+2))/(1-Q(1, ell**3)))
            S += Q(j, 2*ell**(2*k2))/(1-Q(1, ell**2))
            I += (Q(j, 2*ell**(2*k2))/(1-Q(1, ell**2))
                  - Q(j, (ell+1)*ell**(3*k2))/(1-Q(1, ell**3)))
            assert S+I+R == 1
            a, b = Q(ell, ell**2-1), Q(ell, ell**3-1)
            assert R == j*(a-b)
            assert S == Q(1, 2)-j*a/2
        print("Both odd determinant square classes agree, including tails")


def sample(limit):
    cnt = Counter()
    for p, a in traces(limit):
        if p <= 2:
            continue
        disc = a*a-4*p
        k, b = kind(disc, 2), kind(disc, 37)
        cnt["primes"] += 1
        cnt["all", k] += 1
        if b == "R":
            assert pow(p, 18, 37) == 1
            cnt["R37", k] += 1
        if pow(p, 18, 37) == 36:
            cnt["nonsquare", k] += 1
    print(f"37.a1, p <= {limit}, excluding 2 and 37: {cnt['primes']} primes")
    for cond in ("all", "R37", "nonsquare"):
        row = [cnt[cond, k] for k in "SIR"]
        print(cond, "S,I,R at 2:", row, "out of", sum(row))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = ArgumentParser()
    parser.add_argument("--limit", type=int, default=300000)
    args = parser.parse_args()
    for pair in [(2, 6), (2, 8), (3, 4), (5, 3)]:
        finite(*pair)
    sample(args.limit)
