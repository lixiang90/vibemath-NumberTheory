"""Small independent checks for the row formulas, prime groupings and EH test.

Standard library, no external data. Run with python -B -W error, without -O.
The small greedy packings are examples, not numerical estimates for the theorems.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
import json
from math import exp, fsum, gcd, isclose, isqrt, log, pi, prod
from random import Random


def primes(n):
    a = bytearray([1]) * (n + 1)
    a[:2] = b'\x00\x00'
    for p in range(2, isqrt(n) + 1):
        if a[p]:
            a[p*p::p] = b'\x00' * (1 + (n - p*p)//p)
    return [i for i in range(2, n+1) if a[i]]


def density():
    """Check inequalities at rational samples. No actual zeros are computed."""
    def k(s):
        return 2*(2-s)/3 if s <= F(7, 10) else 2*(3+5*s)/15

    def loss(s):
        return 2*(1-s)*(F(7, 8)/k(s)-1)

    assert k(F(11, 16)) == k(F(57, 80)) == F(7, 8)
    assert k(F(7, 10)) == F(13, 15)
    grid = [F(i, 8000) for i in range(4500, 6401)]
    for s in grid:
        b = 2*(1-s)/k(s)
        assert b >= 2*(1-s)+F(1, 50)
        if s <= F(7, 10):
            lo = 1/(2-s)
            assert 1+(1-2*s)*lo == b
        else:
            assert max(3*(1-s)/(1+s), 3*(1-s)/(2*s), 3-10*s/3) <= b
            lo = 10/(6+10*s)
            assert 1+lo*(F(12, 5)-4*s) == b
            delta = b/(F(18, 5)-4*s)
            assert b-(1+(1-2*s)*delta) == (250*(s-F(3, 4))**2+F(3, 8))/(2*(3+5*s)*(9-10*s)) > 0
        assert F(3, 2)*lo >= 1 and 3*lo*(1-s) == b
    assert max(map(loss, grid)) == F(3, 520)
    assert [str(s) for s in grid if loss(s) == F(3, 520)] == ['7/10']
    return {'samples': len(grid), 'height_exponent': '13/15',
            'peak': '7/10', 'square_loss': '3/520', 'first_abs_loss': '3/1040'}


def roles(x):
    # Each string represents the residues at u_1,v_1,...,u_4,v_4.
    return {
        0: ('+-++++--', '+---++--'),
        1: ('+---+-++', '+---+-++'),
        2: ('+-++--+-', '+-++--+-')
    }[x % 3]


def partner(x, j, u, t):
    return (u+2+2*t, u+2-2*t, x-u+2*t, x-u-2*t)[j]


def local_degrees():
    for x in range(3):
        assert ''.join(roles(x)).count('+') == 8
        for pattern in roles(x):
            vals = [1 if c == '+' else 2 for c in pattern]
            for j in range(4):
                assert partner(x, j, vals[2*j], 1) % 3 == vals[2*j+1]

    two, three, triples = 0, 0, 0
    for p in primes(43)[1:]:
        r = p-1
        scale = r*(r-1)
        for sig, tau, h in product((-1, 1), (-1, 1), range(p)):
            rows, cols = Counter(), Counter()
            totals = [Counter() for _ in range(3)]
            for u, t in product(range(1, p), repeat=2):
                v = (sig*u+h+tau*2*t) % p
                if not v:
                    continue
                drop = (sig*u+h) % p == 0 and (v-h) % p == 0
                back = (sig*v-sig*h) % p == 0 and (u+sig*h) % p == 0
                assert drop == back
                if not drop:
                    rows[u] += 1
                    cols[v] += 1
                if p == 3:
                    continue
                if h:
                    k = sum((a-h) % p == 0 for a in (-sig*u, v, -2*tau*t))
                    mass = (r-k)*(r-1)
                else:
                    mass = scale-2
                assert 0 < mass <= scale
                for d, a in zip(totals, (u, v, t)):
                    d[a] += mass
                triples += 1
            assert all(rows[i] == cols[i] == p-2 for i in range(1, p))
            two += 1
            if p >= 5:
                target = (r-1-F(2, r))*scale
                assert all(d[i] == target for d in totals for i in range(1, p))
                three += 1
    return {'two_marginals': two, 'three_marginals': three,
            'nonzero_triples': triples, 'mod_three_schemes': 6}


@lru_cache(None)
def factors(d):
    return [p for p in primes(d) if d % p == 0]


@lru_cache(None)
def mu(d):
    ps = factors(d)
    return 0 if any(d % (p*p) == 0 for p in ps) else (-1)**len(ps)


@lru_cache(None)
def phi(d):
    return sum(gcd(t, d) == 1 for t in range(1, d+1))


@lru_cache(None)
def ram(d, n):
    return sum(r*mu(d//r) for r in range(1, d+1) if d % r == 0 and n % r == 0)


def den_checks():
    cases, low = 0, F(2)
    for q, w, R in product(range(2, 32, 2), range(-42, 43), (1, 4, 11, 25, 40)):
        left = sum(F(mu(d)**2*ram(d, w), phi(d)**2)
                   for d in range(1, R+1) if gcd(d, q) == 1)
        right = sum(F(mu(r)**2, phi(r))*sum(
            F(mu(s), phi(s)**2) for s in range(1, R//r+1) if gcd(s, w*q) == 1)
            for r in range(1, R+1) if w % r == 0 and gcd(r, q) == 1)
        assert left == right and left >= 2-exp(pi*pi/24)
        low = min(low, left)
        cases += 1

    terms = 0
    for q, b, h, w, tau in product((2, 4, 6), (1, 3, 5, 15), (0, 1, 2),
                                   range(-5, 6), (-1, 1)):
        if gcd(q, b) != 1 or gcd(w-h, b) != 1:
            continue
        c = prod(1-F(1, (p-1)**2) for p in factors(b))
        for d in range(1, 24):
            if not mu(d) or gcd(q*b, d) != 1:
                continue
            count = 0
            for t in range(1, b*d+1):
                v = w+tau*q*t
                if gcd(t, b*d) != 1 or gcd(v, b) != 1 or gcd(gcd(w, v-h), b) != 1:
                    continue
                count += ram(d, v)
            left = F(b*mu(d)*count, phi(b)*phi(d)*phi(b*d))
            assert left == c*F(ram(d, w), phi(d)**2)
            terms += 1
    return {'singular_sums': cases, 'minimum_in_sample': str(low),
            'unit_averages': terms}

def anchor_checks():
    x, H, R = 4096, 80, 11
    ps = primes(x)
    logs = {p: log(p) for p in ps}
    aux = [p for p in ps if H//2 <= p <= H]
    theta = fsum(logs[p] for p in aux)

    @lru_cache(None)
    def norm(q, w, tau):
        return fsum(logs[p]*mu(d)*ram(d, (w+tau*q*p) % d)/phi(d)
                    for p in aux for d in range(1, R+1) if gcd(d, q) == 1)/theta

    lo, err, cases = 10.0, 0.0, 0
    for q in (2, 4, 6, 10, 12, 14):
        units = [j for j in range(1, q) if gcd(j, q) == 1]
        for sig, tau, y in product((-1, 1), (-1, 1), (97, 1871, x)):
            col = {j: [p for p in ps if p <= y and p % q == j] for j in units}
            for a, b in product(units, repeat=2):
                center = 2 if sig == 1 else y
                h = center + (b-sig*a-center) % q
                via_rows, via_pairs = [], []
                for u in col[a]:
                    w = sig*u+h
                    z = norm(q, w, tau)
                    assert z > 0
                    lo = min(lo, z)
                    row = fsum(logs[p]*logs.get(w+tau*q*p, 0)
                               for p in aux if 1 <= w+tau*q*p <= y and w+tau*q*p != u)
                    via_rows.append(logs[u]*row/z)
                    for v in col[b]:
                        if v == u:
                            continue
                        t, rem = divmod(tau*(v-w), q)
                        assert rem == 0
                        if H//2 <= t <= H and t in logs:
                            via_pairs.append(logs[u]*logs[v]*logs[t]/z)
                scale = phi(q)/(q*theta)
                direct, split = scale*fsum(via_pairs), scale*fsum(via_rows)
                assert isclose(direct, split, rel_tol=1e-12, abs_tol=1e-10)
                err = max(err, abs(direct-split))
                cases += 1
    return {'comparisons': cases, 'max_float_difference': err,
            'min_normalizer_in_sample': round(lo, 8), 'X': x, 'H': H, 'R': R}


def complete_degrees():
    # The regular completion in the proof of the octuple theorem.
    r, p = 8, 11
    edges = [frozenset(range(8)), frozenset(range(1, 9)), frozenset(range(3, 11))]
    cap = 5
    copies = [(i, t) for i in range(r) for t in range(p)]
    full = [frozenset((v, i, t) for v in e) for e in edges for i, t in copies]
    for v in range(11):
        for slope in range(cap-sum(v in e for e in edges)):
            for t in range(p):
                full.append(frozenset((v, i, (t+slope*i) % p) for i in range(r)))
    assert len(set(full)) == len(full) and all(len(e) == r for e in full)
    deg = Counter(v for e in full for v in e)
    co = Counter(ab for e in full for ab in combinations(sorted(e), 2))
    assert len(deg) == 11*r*p and set(deg.values()) == {cap}
    assert max(co.values()) == 3
    assert max(d for (a, b), d in co.items() if a[0] == b[0]) == 1
    return {'vertices': len(deg), 'edges': len(full), 'degree': cap,
            'max_codegree': max(co.values())}


def greedy(x, H):
    ps = primes(x)
    labels = [p for p in ps if H//2 <= p <= H]
    labels1 = [p for p in labels if p % 3 == 1]
    vertices = [p for p in ps if x//4 <= p <= 3*x//4]
    rng = Random(20261230+x)
    rng.shuffle(labels)
    rng.shuffle(labels1)
    rng.shuffle(vertices)
    used = set()
    full = set(vertices)
    stars, octuples = [], []
    for u in vertices:
        if u in used:
            continue
        vs, ts = [], []
        for j in range(4):
            for t in labels:
                v = partner(x, j, u, t)
                if t not in ts and v in full and v != u and v not in vs and v not in used:
                    vs.append(v)
                    ts.append(t)
                    break
            else:
                break
        if len(vs) == 4:
            stars.append((u, *vs, *ts))
            used.update((u, *vs))

    # Work on a fresh copy. Try one octuple per scheme per label and pass.
    used.clear()
    options = {}
    for t, row in product(labels1, sorted(set(roles(x)))):
        for j in range(4):
            residue = 1 if row[2*j] == '+' else 2
            pairs = []
            for u in vertices:
                if u % 3 != residue:
                    continue
                v = partner(x, j, u, t)
                if v in full and v != u:
                    pairs.append((u, v))
            rng.shuffle(pairs)
            options[t, row, j] = pairs
    again = True
    while again:
        again = False
        for t, row in product(labels1, roles(x)):
            ends = []
            for j in range(4):
                choices = options[t, row, j]
                while choices and not used.isdisjoint(choices[-1]):
                    choices.pop()
                for pair in reversed(choices):
                    if used.isdisjoint(pair) and all(v not in ends for v in pair):
                        ends.extend(pair)
                        break
                else:
                    break
            if len(ends) == 8:
                octuples.append((*ends, t))
                used.update(ends)
                again = True

    def verify(groups, size):
        seen = set()
        for group in groups:
            vs, ts = group[:size], group[size:]
            assert len(set(vs)) == size and set(vs) <= full and seen.isdisjoint(vs)
            seen.update(vs)
            assert set(ts) <= set(labels)
            if size == 5:
                assert len(set(ts)) == 4
                u, a, b, c, d = vs
                residuals = (a-u-2, u-b+2, u+c-x, x-u-d)
                assert residuals == tuple(2*t for t in ts)
            else:
                assert ts[0] in labels1
                a, b, c, d, e, f, g, h = vs
                assert b-a-2 == c-d+2 == e+f-x == x-g-h == 2*ts[0]
        assert groups
        return {'groups': len(groups), 'covered': len(seen),
                'unused': len(full-seen), 'first': groups[0]}

    return {'X': x, 'H': H, 'endpoints': len(full), 'labels': len(labels),
            'labels_mod3_1': len(labels1), 'five': verify(stars, 5),
            'eight': verify(octuples, 8)}


if __name__ == '__main__':
    checks = {'density': density(), 'local': local_degrees(), 'row': den_checks(),
              'anchors': anchor_checks(), 'completion': complete_degrees(),
              'examples': [greedy(n, 1200) for n in (120000, 120004, 120008)]}
    print(json.dumps(checks, indent=2))
