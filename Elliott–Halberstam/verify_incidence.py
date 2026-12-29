"""Finite checks for the incidence and projection bounds in VII and VIII. Python 3.10+."""
from collections import Counter, defaultdict
from math import isqrt


def endpoint_table(n):
    masks = []
    for i in range(n):
        for d in range(1, (n-i+1)//2):
            masks.append(((1 << i) | (1 << (i+d)) | (1 << (i+2*d)),
                          (1 << i) | (1 << (i+2*d))))
    no_ap = no_star = 0
    for mask in range(1, 1 << n):
        if mask.bit_count() <= min(no_ap, no_star):
            continue
        ends = 0
        for triple, outer in masks:
            if triple & mask == triple:
                if outer & ends:
                    break
                ends |= outer
        else:
            no_star = max(no_star, mask.bit_count())
            if not ends:
                no_ap = max(no_ap, mask.bit_count())
    assert no_ap <= no_star <= 2*no_ap
    return no_ap, no_star


def witness(hits):
    # hits are the actual integers, not their positions.
    good = set(hits)
    end = {}
    for t in hits:
        for d in hits:
            if d == t or (t+d) % 2 or (t+d)//2 not in good:
                continue
            if t not in end:
                end[t] = d
                continue
            a = end[t]
            if t+d == 2*a:
                a, d = d, a
            return a, (t-a)//2, (d-a)//2
    raise AssertionError("no common endpoint")


def projections(g, u, v):
    assert u and v and u != v and u+v and g
    # One point for each output y.
    assert len({y for x, y in g}) == len(g)
    n = max(len({x+r*y for x, y in g}) for r in (0, u, 2*u, u+v, 2*v))
    fibers = defaultdict(list)
    for x, y in g:
        fibers[x].append(y)
    seen, given1, given2, nu_fibers = set(), {}, {}, defaultdict(set)
    size = 0
    for x, ys in fibers.items():
        for y in ys:
            for yp in ys:
                size += 1
                d1 = (x+2*u*y, x+2*v*yp)
                d2 = (x+(u+v)*y, x+(u+v)*yp)
                nu = x+u*y+v*yp
                assert d1[0]+d1[1] == 2*nu
                assert u*d2[0]+v*d2[1] == (u+v)*nu
                assert given1.setdefault(d1, nu) == given2.setdefault(d2, nu) == nu
                seen.add((d1, d2))
                assert x+u*y not in nu_fibers[nu]
                nu_fibers[nu].add(x+u*y)
    assert len(seen) == size
    assert max(map(len, nu_fibers.values())) <= n
    assert len(g)**2 <= n*size and size**2 <= n**5 and len(g)**4 <= n**7
    return size


def paths(g):
    # Count paths by successive fiber sums, without storing the cartesian fourth power.
    xs, ys = defaultdict(list), set()
    for x, y in g:
        xs[x].append(y)
        ys.add(y)
    m = max(len(xs), len(ys), len({x+y for x, y in g}))
    d = max(Counter(x-y for x, y in g).values())
    triples = [(x, y, z) for x, row in xs.items() for y in row for z in row]
    weights = [1]*len(triples)
    for f in (lambda a,b,c:(a+b,a+c), lambda a,b,c:(b,c), lambda a,b,c:(a+b,c)):
        nxt = Counter()
        for t, w in zip(triples, weights):
            nxt[f(*t)] += w
        weights = [nxt[f(*t)] for t in triples]
    count = sum(weights)
    size = len(triples)
    assert count*m**6 >= size**4 and count <= size*m*m*d
    assert len(g)**6 <= m**11*d
    return size, count


def blocks(label, aa, x, q0, p, threshold):
    width = p*q0
    nblocks = (x+width-1)//width
    heavy = light = total = vtotal = 0
    grouped = defaultdict(list)
    aa = sorted(aa)
    aset = set(aa)
    for q in range(q0//2+1, q0+1):
        counts = [0]*q
        for n in aa:
            counts[n % q] += 1
        a = counts.index(max(counts))
        total += counts[a]
        data = defaultdict(list)
        for n in range(a or q, x+1, q):
            if n in aset:
                data[(n-1)//width].append(n)
        for block, hits in data.items():
            assert len(hits) <= 2*p
            if len(hits) <= threshold:
                light += len(hits)
                continue
            heavy += 1
            r, uu, vv = witness(hits)
            assert uu % q == vv % q == 0
            u, v = uu//q, vv//q
            assert max(abs(u), abs(v)) < p
            assert all(r+i*q in hits for i in (0, u, 2*u, u+v, 2*v))
            grouped[block, u, v].append((r, q))
    byblock = Counter()
    m = Counter((n-1)//width for n in aa)
    for (block, u, v), g in grouped.items():
        assert len(g)**4 <= m[block]**7
        vtotal += projections(g, u, v)
        byblock[block] += len(g)
    for i, num in byblock.items():
        assert num**7 <= q0**3 * (4*p*p)**4 * m[i]**7
    assert sum(byblock.values()) == heavy
    first_term = threshold*nblocks*((q0+1)//2)
    assert light <= first_term and total-light <= 2*p*heavy
    assert max(0, total-first_term)**7 <= (2*p*len(aa))**7*(4*p*p)**4*q0**3
    print(label, len(aa), total, light, heavy, len(grouped), vtotal)


def run():
    table = {}
    for n in range(4, 19, 2):
        table[n] = endpoint_table(n)
        print("length", n, "r3,b", *table[n])
    g = [(i, j) for i in range(31) for j in range(27) if (i+2*j) % 5 < 3]
    print("VII edges,V,paths", len(g), *paths(g))
    f = [(n % 7, n) for n in range(1, 101)]
    print("VIII signed slopes", sum(projections(f, u, v) for u in range(-4, 5)
                                    for v in range(-4, 5) if u and v and abs(u) != abs(v)))
    x, q0, p = 32768, 128, 8
    full = range(1, x+1)
    prime = bytearray([1])*(x+1)
    prime[:2] = b"\0\0"
    for i in range(2, isqrt(x)+1):
        if prime[i]:
            prime[i*i::i] = bytes(1 + (x-i*i)//i)
    few = set()
    for q in range(q0//2+1, q0+1):
        few.update(range(1+(q*q//13) % q, x+1, q))
    for label, aa in [("full", full), ("avoid5", [n for n in full if n % 5]),
                      ("union", few), ("primes", [n for n in full if prime[n]])]:
        blocks(label, aa, x, q0, p, table[2*p][1])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    run()
