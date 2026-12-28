"""Checks for XXXVII--XLI. Standard library only, Python 3.10+."""
from fractions import Fraction as F
from itertools import combinations, product
from math import fsum, gcd, isclose, isqrt, log, prod

if not __debug__:
    raise RuntimeError("Keep Python assertions enabled.")


def subset_sum(values, sign):
    """Zeta / Moebius transform over supersets."""
    a = values[:]
    for bit in range((len(a)-1).bit_length()):
        for s in range(len(a)):
            if not (s >> bit & 1):
                a[s] += sign * a[s | (1 << bit)]
    return a


def graph_check(n, edges):
    # Inclusion probabilities, then exact probabilities for every configuration.
    p = [F(1, 4*n+i) for i in range(n)]
    bad = [(1 << i) | (1 << j) for i, j in edges]
    incl = [F(0) if any(s & b == b for b in bad)
            else prod((p[i] for i in range(n) if s >> i & 1), start=F(1))
            for s in range(2**n)]
    exact = subset_sum(incl, -1)
    assert min(exact) >= 0 and sum(exact) == 1
    assert subset_sum(exact, 1) == incl
    assert all(exact[s] == 0 for s in range(2**n) if any(s & b == b for b in bad))
    for i, j in combinations(range(n), 2):
        pair = (1 << i) | (1 << j)
        assert incl[pair] == (0 if pair in bad else p[i]*p[j])
    return sum(t > 0 for t in exact)


def graphs():
    pairs = list(combinations(range(5), 2))
    for mask in range(1 << len(pairs)):
        graph_check(5, [edge for j, edge in enumerate(pairs) if mask >> j & 1])
    points = list(range(101, 116, 2))
    edges = [(i, j) for i, j in combinations(range(8), 2)
             if points[j]-points[i] == 2 or points[i]+points[j] == 216]
    print("graphs", 1 << len(pairs), "events", 2**15,
          "special edges", len(edges), "possible sets", graph_check(8, edges))


def coord_mean(f, bit, probs):
    b = 1 << bit
    return [(1-probs[bit])*f[z & ~b]+probs[bit]*f[z | b] for z in range(len(f))]


def split(f, mask, probs):
    g = f[:]
    for i in range(len(probs)):
        e = coord_mean(g, i, probs)
        g = [v-u for v, u in zip(g, e)] if mask >> i & 1 else e
    return g


def masses(probs):
    return [prod(p if z >> i & 1 else 1-p for i, p in enumerate(probs))
            for z in range(1 << len(probs))]


def dot(f, g, weights):
    return sum(a*b*w for a, b, w in zip(f, g, weights))


def exact_blocks():
    probs = [F(3, 8), F(7, 18), F(13, 30), F(19, 42)]
    mu = masses(probs)
    f = [F(z*z+5, 3+z) for z in range(16)]
    g = [F((7*z+2) % 11, 5+z) for z in range(16)]
    pf, pg = [[split(h, s, probs) for s in range(16)] for h in (f, g)]
    assert all(sum(row[z] for row in pf) == f[z] for z in range(16))
    assert all(dot(pf[s], pg[t], mu) == 0 for s in range(16)
               for t in range(16) if s != t)
    assert sum(dot(a, b, mu) for a, b in zip(pf, pg)) == dot(f, g, mu)
    # All partitions into two labelled nonempty blocks, two independent copies.
    for b in range(1, 15):
        c = 15 ^ b
        inner = sum(dot(pf[s], pg[s], mu) for s in range(16) if s & b and s & c)
        alt = 0
        for z, u in product(range(16), repeat=2):
            def difference(h):
                return h[z]-h[(z & b) | (u & c)]-h[(z & c) | (u & b)]+h[u]
            alt += mu[z]*mu[u]*difference(f)*difference(g)
        assert inner == alt/4
    print("orthogonal 240 cross terms, 14 labelled two-block partitions")


def mark_checks():
    # In each band two prime labels have exponents zero, one or two.
    d = 3
    total = 0
    for exponents in product(range(3), repeat=2*d):
        choices = [[2*i+j for j in (0, 1) if exponents[2*i+j]] for i in range(d)]
        for mask in range(1 << d):
            indices = [i for i in range(d) if mask >> i & 1]
            mass = F(0)
            for marks in product(*(choices[i] for i in indices)):
                rest = [e-int(j in marks) for j, e in enumerate(exponents)]
                mass += prod(F(1, 1+sum(x > 0 for x in rest[2*i:2*i+2]))
                             for i in range(d))
            assert 0 <= mass <= 1
            if mask == 7 and max(exponents) <= 1:
                assert mass == int(all(choices))
            total += 1
    print("partial mark inequalities", total)


def primes(limit):
    prime = bytearray(b"\x01")*(limit+1)
    prime[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit)+1):
        if prime[p]:
            prime[p*p::p] = bytes((limit-p*p)//p+1)
    return prime


def block_trials(prime):
    # A finite four-coordinate product. No large-X assumptions on these bands.
    bands = [(3, 5), (7, 11), (13, 17), (19, 23)]
    probs = [u/(u+v) for u, v in bands]
    mu = masses(probs)
    coords = [prod(pair[z >> i & 1] for i, pair in enumerate(bands)) for z in range(16)]
    scale = prod(1/u+1/v for u, v in bands)
    small = 2*3*5*7
    cw = small/48

    def delta(v):
        return (log(v) if prime[v] else 0.0) - (cw if gcd(v, small) == 1 else 0.0)

    for label in ("diff", "sum"):
        layers = [[] for _ in range(5)]
        direct = []
        for t in range(1, 256, 2):
            rho = prod(1/(1+sum(t % p == 0 for p in pair)) for pair in bands)
            ms = [a*t-2 for a in coords]
            ns = [m-2 if label == "diff" else 2**23-m for m in ms]
            f = [delta(n) for n in ns]
            # r/X and the factor X in the measure cancel.
            g = [(m+2)*delta(m) for m in ms]
            direct.extend(rho*delta(n)*delta(m) for n, m in zip(ns, ms))
            for s in range(16):
                layers[s.bit_count()].append(rho*scale/t*dot(
                    split(f, s, probs), split(g, s, probs), mu))
        values = [fsum(a) for a in layers]
        assert isclose(fsum(direct), fsum(values), rel_tol=1e-11, abs_tol=1e-9)
        print(label, "orders", *(f"{v:.5f}" for v in values),
              "total", f"{fsum(direct):.5f}")


def row_trials(prime):
    small = [p for p in range(2, 20) if prime[p]]
    P = prod(small)
    cw = prod(p/(p-1) for p in small)
    pivots = [2, 4, 6, 8]
    divisors = [s for s in range(32, 212) if prime[s]]
    for e in (14, 17, 20):
        x = 1 << e
        for label in ("diff", "sum"):
            # n in (X,2X], m=n+2 or m=3X-n.
            left = x+3 if label == "diff" else x
            rows = {}
            for m in range(left, left+x):
                if gcd(m, P) != 1:
                    continue
                hit = next(((t, v) for t in divisors for v in pivots
                            if (m+v) % t == 0), None)
                if hit is not None:
                    key = ((m-left)//(x//8), m % 6, *hit)
                    row = rows.setdefault(key, [0, 0, 0.0])
                    row[0] += 1
                    row[1] += int(prime[m])
                    row[2] += log(m) if prime[m] else 0.0
            true_pairs = rough = active = found = same = both = 0
            diagonal = baseline = active_base = neighbour = 0.0
            for n in range(x+1, 2*x+1):
                if not prime[n]:
                    continue
                m = n+2 if label == "diff" else 3*x-n
                if prime[m]:
                    true_pairs += 1
                    diagonal += log(n)*log(m)
                if gcd(m, P) != 1:
                    continue
                rough += 1
                baseline += log(n)*cw
                hit = next(((t, v) for t in divisors for v in pivots
                            if (m+v) % t == 0), None)
                if hit is None:
                    continue
                key = ((m-left)//(x//8), m % 6, *hit)
                size, number, weighted = rows[key]
                if size > 1:
                    active += 1
                    active_base += cw * log(n)
                    found += number > int(prime[m])
                    same += int(prime[m])
                    both += bool(prime[m]) and number > 1
                    neighbour += log(n)*(weighted-(log(m) if prime[m] else 0))/(size-1)
            assert found <= active <= rough and true_pairs <= rough
            assert max(0, same+found-active) <= both <= min(same, found) and same <= true_pairs
            print(label, e, "rough, active, found, same, both, pairs",
                  rough, active, found, same, both, true_pairs,
                  "B/M B/active T/M", f"{neighbour/baseline:.6f}",
                  f"{neighbour/active_base:.6f}", f"{diagonal/baseline:.6f}")


if __name__ == "__main__":
    graphs()
    exact_blocks()
    mark_checks()
    flags = primes(2**23)
    block_trials(flags)
    row_trials(flags)
