"""Independent finite checks for graph-lattices, graph-critical and later papers.
Run with Python 3.10+, alongside check_graph.py and graph_data.py. No downloads.
"""
from collections import Counter
from fractions import Fraction as Rat
from itertools import product
from math import gcd, isqrt
from random import Random
import json

import check_graph as cg

if not __debug__:
    raise RuntimeError("Checks require assertions.")


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n)+1))


def test_sparse():
    # Same input has a large nonconstant Fourier value at three prime levels.
    n, b = 10**7, 10**6
    pp = [p for p in range(b+1, b+50) if prime(p)]
    assert len(pp) >= 3
    widths = [n*abs(Rat(1, p)-Rat(1, b)) for p in pp]
    assert max(widths) <= Rat(1, 100)
    return dict(length=n, primes=pp, max_turns=str(max(widths)))


def test_lattice():
    coeffs = bases = 0
    for Q in (4, 8, 11, 13):
        C = {d: cg.W(Rat(d, Q)) for d in range(1, 4*Q)}
        G = {b: sum(w*Rat(Q, d) for d, w in C.items() if d % b == 0)
             for b in C}
        for t in range(-Q*Q, Q*Q+1):
            lhs = sum(w for d, w in C.items() if t % d == 0)/Q
            rhs = sum(g*cg.ram(b, t) for b, g in G.items())/(Q*Q)
            assert lhs == rhs
            coeffs += 1
    # The exact change of lattice basis in graph-critical (10), before the limit.
    for m in range(1, 10):
        q = 3*m*m
        for h, j, r in product(range(m), range(-3, 4), range(-3, 4)):
            alpha = Rat(h, m)
            d = q*(j+alpha*r)-r
            a = j+alpha*q*(j+alpha*r)
            assert d.denominator == a.denominator == 1
            assert q*(a-alpha*d)-d == r
            assert a-alpha*d-alpha*r == j
            assert ((j+alpha*r).denominator == 1) == (h*r % m == 0)
            bases += 1
    return dict(matrix_entries=coeffs, changes_of_basis=bases)


def test_filters():
    fejer = dual = 0
    for d in range(1, 46):
        for u in range(1, 100):
            k = u//gcd(u, d)
            assert Rat(cg.ram(u, d), cg.phi(u)) == Rat(cg.mu(k), cg.phi(k))
            dual += 1
    for D in (2, 3, 4, 7, 10, 15):
        H = D+1
        for u in range(1, 90):
            wl = [Rat(2*(D+1-d), D*(D+1)) for d in range(1, D+1)]
            bu = sum(alpha*Rat(cg.ram(u, d), cg.phi(u))
                     for d, alpha in enumerate(wl, 1))
            grouped = sum(cg.ram(u, i-j) for i in range(H) for j in range(H))
            assert bu == (Rat(grouped, H*cg.phi(u))-1)/D
            all_nonzero = sum(u*int((i-j) % u == 0)-1
                              for i in range(H) for j in range(H))
            assert all_nonzero == (H % u)*(u-H % u)
            fejer += 1
    return dict(ramanujan_duality=dual, triangles=fejer)


def test_local():
    moments = resonances = cases = 0
    for p in cg.primes(43):
        for t in range(1, p):
            z = Rat(0)
            for a in range(p):
                b = (t-a) % p
                z += Rat(1, (p-1)**(int(bool(a))+int(bool(b))))
            assert z == Rat(2, p-1)+Rat(p-2, (p-1)**2)
            assert z <= Rat(3, p-1)
            resonances += 1
        for nu in (1, 2):
            if nu >= p:
                continue
            v = [Rat(nu-p*int(j < nu), p-nu) for j in range(p)]
            assert sum(v) == 0 and sum(x*x for x in v)/p == Rat(nu, p-nu)
            moments += 1
        for q, a, b in [(1, 1, 1), (p, 1, 1), (p, 1, p-1), (p+1, 1, 1)]:
            for sign in (1, -1):
                for c in range(-2, 3):
                    h0 = b-sign*a-q*c
                    pairs = [(i, j) for i in range(p) for j in range(p)
                             if (a+q*i) % p and (b+q*j) % p]
                    ok = sum((j-sign*i+c) % p != 0 for i, j in pairs)
                    got = Rat(ok*p, len(pairs)*(p-1))
                    exp = (Rat(1) if q % p == 0 else
                           1-Rat(1, (p-1)**2) if h0 % p == 0
                           else 1+Rat(1, (p-1)**3))
                    assert got == exp
                    cases += 1
    return dict(sieve_moments=moments, resonances=resonances, local_factors=cases)


def test_pins():
    # Count formal prime labels. The two methods must have identical multiplicities.
    count = 0
    for X in (101, 199):
        primes = cg.primes(X)
        for q in range(1, 18):
            for a in cg.units(q):
                x = [v for v in primes if v % q == a]
                for d in range(1, 10):
                    direct = Counter()
                    parts = Counter()
                    for n, m in product(x, repeat=2):
                        z = abs(n-m)//q
                        if z % d == 0 and prime(z//d):
                            direct[tuple(sorted((n, m, z//d)))] += d
                    for r in range(a, q*d, q):
                        if gcd(r, q*d) > 1:
                            continue
                        col = [v for v in primes if v % (q*d) == r]
                        for n, m in product(col, repeat=2):
                            z = abs(n-m)//(q*d)
                            if prime(z):
                                parts[tuple(sorted((n, m, z)))] += d
                    assert direct == parts
                    count += 1
    return count


def cube(v, k):
    if k == 1:
        return sum(v)**2
    return sum(cube([v[i]*v[i+abs(h)] for i in range(len(v)-abs(h))], k-1)
               for h in range(-len(v)+1, len(v)))


def test_boxes():
    rng = Random(120230)
    cases = 0
    for k, n in [(2, 24), (3, 13)]:
        for r in range(9):
            f = [rng.randint(-4, 4) for _ in range(n)]

            def S(q):
                return sum(cube(f[a::q], k) for a in range(q))
            for q in (1, 2, 3):
                for d in range(2, 7):
                    assert 0 <= S(q) <= d**k * S(q*d)
                    cases += 1
    weights = Counter(i*j for i in range(-5, 6) for j in range(-5, 6))
    total = Counter({0: 1})
    for _ in range(4):
        tmp = Counter()
        for t, a in weights.items():
            for v, b in total.items():
                tmp[t+v] += a*b
        total = tmp
    assert sum(total.values()) == 11**8
    smallest = min(total[t] for t in range(-25, 26))
    assert smallest > 0
    return dict(restriction_cases=cases, four_products_min=smallest)


def fibres():
    import graph_data as gd
    import numpy as np
    checks = 0
    worst = 0.
    for Q, N, pieces in [(3, 13, 5), (5, 19, 7), (4, 16, 9)]:
        n = np.arange(N)
        fine = np.arange(pieces*N)
        g = np.exp(1j*(fine**2+.2*fine))*np.cos(fine/3.)
        freqs = [a/d for d in range(1, Q+1) for a in cg.units(d)]
        weights = np.array([np.cos(d) for d in range(1, Q+1) for _ in cg.units(d)])
        edges = np.exp(2j*np.pi*np.outer(n, freqs))
        C = (edges*weights) @ edges.T.conj() / Q**2
        for theta in [0., 1./7, .371343]:
            v = g.reshape(N, pieces) * np.exp(2j*np.pi*theta*n[:, None])
            lhs = np.vdot(v, C @ v)/(Q**2*pieces)
            z = (np.array(freqs)[:, None]-theta+np.arange(pieces)).ravel()
            ft = np.exp(-2j*np.pi*np.outer(z, fine)/pieces) @ g/(Q**2*pieces)
            rhs = np.repeat(weights, pieces) @ (np.abs(ft)**2)
            worst = max(worst, abs(lhs-rhs))
            checks += 1
    assert worst < 1.e-11
    return dict(grids=checks, maximum_error=float(worst))


def pulses():
    # Exact finite matrix-vector application by linear convolution (zero padding).
    import graph_data as gd
    import numpy as np
    from scipy.linalg import matmul_toeplitz
    rows = []
    target = float(gd.w(1.25)-gd.w(1.5)/2)
    for Q in (32, 64, 128, 256, 512):
        N = Q*Q
        axis = np.arange(N)
        s = axis/N
        z = np.zeros(N)
        for lo in (.01, .76):
            z += np.sin(np.pi*np.clip((s-lo)/.23, 0., 1.))**2
        a = np.zeros(N)
        for d in range(Q, 4*Q):
            a[::d] += gd.W(d/Q)/Q
        f = z*np.exp(2j*np.pi*axis/(Q//2))
        g = z+f.real
        vals = []
        for v in (f, g):
            Av = matmul_toeplitz((a, a), v, workers=1)
            vals.append(float((np.vdot(v, Av)/np.vdot(v, v)).real))
        rows.append([Q]+[round(v, 7) for v in vals])
    assert abs(rows[-1][1]-target) < .05 and abs(rows[-1][2]-target/3) < .05
    return dict(values=rows, limits=[round(target, 7), round(target/3, 7)])


def prime_edges():
    import graph_data as gd
    import numpy as np
    X = 240240
    f = gd.prime_weights(X)
    pp = np.flatnonzero(f)
    rows = []
    for q in (210, 420, 770, 910):
        a = 17
        for sig, h in [(1, 0), (1, 2), (-1, X)]:
            b = (sig*a+h) % q
            assert gcd(a*b, q) == 1
            p = pp[q % pp != 0]
            tau = float(np.prod(np.where(h % p == 0, 1.-1./(p-1)**2,
                                                    1.+1./(p-1)**3)))
            u = np.arange(a, X+1, q)
            u = u[f[u] != 0]
            v = np.arange(b, X+1, q)
            v = v[f[v] != 0]
            s = np.abs(v[None, :]-sig*u[:, None]-h)//q
            t = float(f[u] @ f[s] @ f[v])
            main = (X/cg.phi(q))**2 * tau
            rows.append([q, a, sig, h, round(t/main, 6)])
    return rows


if __name__ == "__main__":
    print(json.dumps(dict(sparse=test_sparse(), lattice=test_lattice(),
                          filters=test_filters(), local=test_local(),
                          lifted_counts=test_pins(), boxes=test_boxes(),
                          fibres=fibres(), pulse=pulses(), triples=prime_edges()),
                     sort_keys=True, indent=2))
