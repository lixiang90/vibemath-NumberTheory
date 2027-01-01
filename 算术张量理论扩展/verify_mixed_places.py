"""Finite return quotients and weighted residues. Python 3.10+, stdlib only.

For each local model, construct (time x G)/stabilizer first. Compute the
invariant multiplicities from fixed points. Compare with the Frobenius
eigenspaces on inertia invariants. Exact modular arithmetic is sufficient
because the projected integer ranks are bounded well below the modulus.
No output here relies on a zero or pole of a global L-function.
"""
from fractions import Fraction as Q
from itertools import permutations

P = 1201
assert all(P % j for j in range(2, 35))
E = (0, 1, 2)
s = (1, 0, 2)
c = (1, 2, 0)


def mul(a, b):
    return tuple(a[i] for i in b)


def power(g, k):
    t = E
    for _ in range(k):
        t = mul(t, g)
    return t


def order(g):
    return next(j for j in range(1, 7) if power(g, j) == E)


def cyclic(g):
    return tuple(power(g, j) for j in range(order(g)))


def root(m):
    return next(z for z in range(1, P) if pow(z, m, P) == 1
                and all(pow(z, j, P) != 1 for j in range(1, m)))


def sign(g):
    return (-1) ** sum(g[i] > g[j] for j in range(3) for i in range(j))


def average(total, size):
    return total * pow(size, -1, P) % P


def check(G, inertia, sigma, chars, scale):
    """Time has 'scale' ticks per log(p), including intermediate phases."""
    f = next(j for j in range(1, 7) if power(sigma, j) in inertia)
    N = f * scale
    D = {mul(i, power(sigma, j)) for i in inertia for j in range(f)}
    assert len(D) == len(inertia)*f and D <= set(G)
    assert all(mul(i, j) in D for i in D for j in D)
    assert {mul(sigma, i) for i in inertia} == {mul(i, sigma) for i in inertia}
    stabilizer = [(j*scale, mul(i, power(sigma, j)))
                  for i in inertia for j in range(f)]

    def coset(t, g):
        return min(((t+k) % N, mul(g, h)) for k, h in stabilizer)

    X = {coset(t, g) for t in range(N) for g in G}
    assert len(X)*len(inertia) == scale*len(G)
    fixed = {(t, g): sum(coset(t+u, mul(g, x)) == (u, x) for u, x in X)
             for t in range(N) for g in G}
    zeta = root(N)
    found = {}
    for label, chi in chars.items():
        assert len(X)*chi(E) < P
        spectrum = []
        for k in range(N):
            actual = average(sum(fixed[t, g]*chi(g)*pow(zeta, -k*t, P)
                                 for t in range(N) for g in G), N*len(G))
            expected = average(sum(chi(mul(i, power(sigma, j))) *
                                   pow(zeta, -scale*k*j, P)
                                   for i in inertia for j in range(f)), len(D))
            assert actual == expected <= chi(E)
            spectrum.append(actual)
        assert spectrum == spectrum[:f]*scale
        assert sum(spectrum[:f]) == average(sum(chi(i) for i in inertia), len(inertia))
        if label == "regular":
            assert spectrum == [len(G)//len(D)]*N
        found[label] = spectrum
    return found


def residues():
    m, d = 3, (1, 2, 1, 2)
    points = [(0, 0, 2, -1), (1, 1, -1, -1), (1, -1, 1, 0)]
    for k, r in enumerate(points):
        masses = [Q(v*t, m) for v, t in zip(d, r)]
        assert sum(masses) == 0
        assert [m*t/v for v, t in zip(d, masses)] == list(r)
        trace = [sum(masses[:2])*m, sum(masses[2:])*m]
        assert trace == [[0, 0], [3, -3], [-1, 1]][k]
        for b in ((2, -1), (0, 1), (5, 5)):
            assert sum(d[i]*r[i]*b[i//2] for i in range(4)) == sum(
                x*y for x, y in zip(b, trace))
        if k == 0:
            assert -m*sum(x*y for x, y in zip(masses, r)) == -6


def main():
    G = tuple(permutations(E))
    I0, I2, I3 = cyclic(E), cyclic(s), cyclic(c)
    characters = {
        "trivial": lambda g: 1, "sign": sign,
        "standard": lambda g: sum(i == j for i, j in enumerate(g))-1,
        "regular": lambda g: len(G)*int(g == E),
    }
    runs = 0
    for scale in (1, 2, 4):
        for inertia, sigma in ((I0, E), (I0, s), (I0, c), (I2, E), (I3, s), (G, s)):
            spec = check(G, inertia, sigma, characters, scale)
            if inertia == I3 and sigma == s:
                assert spec["standard"] == [0]*(2*scale)
                assert spec["sign"] == [0, 1]*scale
            runs += sum(map(len, spec.values()))
        # A non-self-dual pair detects the sign of the time exponent.
        z = pow(root(3*scale), scale, P)
        chars = {"char1": lambda g: pow(z, I3.index(g), P),
                 "char2": lambda g: pow(z, 2*I3.index(g), P)}
        spec = check(I3, I0, c, chars, scale)
        assert spec["char1"] == [0, 1, 0]*scale
        assert spec["char2"] == [0, 0, 1]*scale
        runs += sum(map(len, spec.values()))
    residues()
    print(f"OK: {runs} exact phase multiplicities over F_{P}, C3 orientation, cubic trace")


if __name__ == "__main__":
    main()
