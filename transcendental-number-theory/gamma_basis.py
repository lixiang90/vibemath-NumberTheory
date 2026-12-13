"""A compatible table for normalized rational Gamma values (Python 3.10+).

    python gamma_basis.py --through 20
    python gamma_basis.py --reduce 1/12
    python gamma_basis.py --level 45
    python gamma_basis.py

The matrix test and function-equation reductions use exact arithmetic.
No numerical transcendence test is made.
"""
from argparse import ArgumentParser
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd, isqrt


def powers(n):
    """Yield each prime p and its exact power q dividing n."""
    p = 2
    while p * p <= n:
        if n % p == 0:
            q = 1
            while n % p == 0:
                n //= p
                q *= p
            yield p, q
        p += 1
    if n > 1:
        yield n, n


def divisors(n):
    return sorted({v for t in range(1, isqrt(n) + 1) if n % t == 0 for v in (t, n // t)})


def layer_count(n):
    """Number of primitive odd characters, using local dimensions and traces."""
    if n < 3:
        return 0
    dim, trace = 1, 1
    for p, q in powers(n):
        dim *= (p - 2) if q == p else (q // (p * p)) * (p - 1)**2
        if q == 2 or q // p > 2:
            trace = 0
        else:
            trace *= -1
    return (dim - trace) // 2


def local(p, q):
    """Return (residue, sign); zero means the distinguished singleton."""
    if q == 2:
        return []
    r = q // p
    if r <= 2:
        h = (q - 1) // 2
        return [(a, 1) for a in range(1, h)] + [(q-a, -1) for a in range(1, h)] + [(h, 0)]
    keep = [u + j*r for u in range(1, (r + 1)//2) if gcd(u, p) == 1
            for j in range(p - 1)]
    return [(a, 1) for a in keep] + [(q-a, -1) for a in keep]


@cache
def layer(n):
    if n < 3:
        return ()
    factors = list(powers(n))
    weights = [(n // q) * pow(n // q, -1, q) for p, q in factors]
    nums = []
    for word in product(*(local(p, q) for p, q in factors)):
        sign = next((s for a, s in word if s), 0)
        if sign < 0 or (not sign and len(word) % 2 == 0):
            continue
        a = sum(w * x for w, (x, s) in zip(weights, word, strict=True)) % n
        nums.append(min(a, n-a))
    if len(nums) != layer_count(n) or len(set(nums)) != len(nums):
        raise ArithmeticError(f"layer dimension or duplicates at {n}")
    return tuple(Fraction(a, n) for a in sorted(nums))


def table(n):
    return [x for d in divisors(n) for x in layer(d)]


def solve(n):
    """2n*C_B on the left; all half-table columns on the right. No rounding."""
    basis = table(n)
    pivots = [int(x*n) for x in basis]
    units = [u for u in range(1, (n+1)//2) if gcd(u, n) == 1]
    k = len(units)
    if len(pivots) != k:
        raise ArithmeticError(f"dimension at level {n}")
    m = n // 2
    mat = [[2*(u*a % n)-n for a in pivots + list(range(1, m+1))] for u in units]
    # Pivot, eliminate over Z, then solve each column by exact division.
    for j in range(k):
        row = next(i for i in range(j, k) if mat[i][j])
        mat[j], mat[row] = mat[row], mat[j]
        v = mat[j]
        for i in range(j+1, k):
            w = mat[i]
            if not w[j]:
                continue
            part = [v[j]*w[t] - w[j]*v[t] for t in range(j+1, k+m)]
            g = gcd(*part)
            mat[i] = [0]*(j+1) + [x // g for x in part]
    coords = [[0]*m for _ in range(k)]
    for i in reversed(range(k)):
        row = mat[i]
        for j in range(m):
            b = row[k+j] - sum(row[h]*coords[h][j] for h in range(i+1, k))
            q, r = divmod(b, row[i])
            if r:
                raise ArithmeticError(f"non-integral coordinate at {(n, i, j)}")
            coords[i][j] = q
    # Return sparse coefficients and directly re-evaluate every original row.
    result = []
    for j in range(m):
        w = {x: coords[i][j] for i, x in enumerate(basis) if coords[i][j]}
        if any((n // gcd(n, j+1)) % x.denominator for x in w):
            raise ArithmeticError("coordinate outside the divisor layers")
        support = [(int(n*x), a) for x, a in w.items()]
        for u in units:
            if sum(a*(2*(u*b % n)-n) for b, a in support) != 2*(u*(j+1) % n)-n:
                raise ArithmeticError("incorrect centered column")
        result.append(w)
    return result


def reduce_fraction(x):
    if not 0 < x < 1:
        raise ValueError("argument must be strictly between zero and one")
    n, a = x.denominator, x.numerator
    sign = 1 if 2*a <= n else -1
    w = {y: sign*b for y, b in solve(n)[min(a, n-a)-1].items()}
    exponent = Fraction(1-sum(w.values()), 2)
    return w, exponent


def subtract(target, multiplier, source):
    """Return target - multiplier * source for sparse integer vectors."""
    out = target.copy()
    for i, z in source.items():
        t = out.get(i, 0) - multiplier*z
        if t:
            out[i] = t
        else:
            out.pop(i, None)
    return out


def relations(n):
    # Tags (0, a) for reflection and (p, a) for p-fold multiplication.
    rows = {}
    for a in range(1, n//2+1):
        rows[0, a] = subtract({a: 1}, -1, {n-a: 1})
    for p, q in powers(n):
        step = n // p
        for a in range(1, step):
            rows[p, a] = subtract({i: 1 for i in range(a, n, step)}, 1, {a*p: 1})
    return rows


def relation_lattice(rows):
    """Integer echelon form. Keep every row in the original generators."""
    pivots = {}
    for tag, v in rows.items():
        coeff = {tag: 1}
        while v:
            i = min(v)
            if i not in pivots:
                pivots[i] = v, coeff
                break
            old, old_coeff = pivots[i]
            q = v[i] // old[i]
            v = subtract(v, q, old)
            coeff = subtract(coeff, q, old_coeff)
            if i in v:
                # Nonzero Euclidean remainder: swap into the pivot position.
                pivots[i], (v, coeff) = (v, coeff), pivots[i]
    return pivots


def combination(rows, pivots, target):
    v, c = target, {}
    while v:
        i = min(v)
        if i not in pivots:
            return None
        old, old_coeff = pivots[i]
        q, rem = divmod(v[i], old[i])
        if rem:
            return None
        v = subtract(v, q, old)
        c = subtract(c, -q, old_coeff)
    check = {}
    for tag, mult in c.items():
        check = subtract(check, -mult, rows[tag])
    if check != target:
        raise ArithmeticError("failed to reconstruct a relation")
    return c


def multiplier(n, a, w, rows, pivots):
    """Certify the relation by function equations, then evaluate the constants."""
    target = subtract({a: 1}, 1, {int(n*y): b for y, b in w.items()})
    for e in (1, 2):
        c = combination(rows, pivots, {b: e*v for b, v in target.items()})
        if c is not None:
            break
    else:
        raise ArithmeticError(f"failed to certify twice the relation at {n}, {a}")
    coeffs = {}

    def add(key, value):
        coeffs[key] = coeffs.get(key, Fraction()) + value

    for (p, b), t in c.items():
        if p:
            add('2', Fraction((p-1)*t, 2*e))
            add(str(p), Fraction(t, e)*(Fraction(1, 2)-Fraction(b*p, n)))
        else:
            x = Fraction(b, n)
            # Exact special values of sin(pi*x).
            v = Fraction(-t, e)
            if x == Fraction(1, 6):
                add("2", -v)
            elif x == Fraction(1, 4):
                add("2", -v/2)
            elif x == Fraction(1, 3):
                add("3", v/2)
                add("2", -v)
            elif x != Fraction(1, 2):
                add(f"sin(pi*{x})", v)
    return e, {k: v for k, v in sorted(coeffs.items()) if v}


def verify():
    total = 0
    certificates = 0
    doubled = 0
    for d in range(3, 1001):
        assert (layer_count(d) > 0) == (d != 12 and d % 4 != 2)
        assert 2*sum(layer_count(m) for m in divisors(d)) == sum(gcd(u, d) == 1 for u in range(d))
    for n in [*range(2, 121), 180, 210, 315, 420]:
        for d in divisors(n):
            if d >= 3:
                assert (Fraction(1, d) in layer(d)) == (d != 12 and d % 4 != 2)
        sol = solve(n)
        total += len(sol)
        if n <= 120 or n == 420:
            rows = relations(n)
            pivots = relation_lattice(rows)
            for a, w in enumerate(sol, 1):
                e, k = multiplier(n, a, w, rows, pivots)
                certificates += 1
                doubled += (e == 2)
                if n == 12 and a == 1:
                    assert e == 2
                    assert k == {'2': Fraction(1, 2), '3': Fraction(3, 8),
                                 'sin(pi*5/12)': Fraction(1, 2)}
                if n == 6 and a == 1:
                    assert k == {'2': Fraction(-1, 3), '3': Fraction(1, 2)}
        if n % 2:
            assert all(sum(w.values()) % 2 == 1 for w in sol)
    assert reduce_fraction(Fraction(1, 12)) == (
        {Fraction(1, 3): 1, Fraction(1, 4): 1}, Fraction(-1, 2))
    assert reduce_fraction(Fraction(1, 6)) == (
        {Fraction(1, 3): 2}, Fraction(-1, 2))
    assert reduce_fraction(Fraction(1, 2)) == ({}, Fraction(1, 2))
    assert reduce_fraction(Fraction(2, 3)) == ({Fraction(1, 3): -1}, 1)
    assert set(table(15)) < set(table(45))
    print("Dimensions and exceptional denominators: 3..1000 OK")
    print("Exact integral solves: 2..120, 180, 210, 315, 420 OK")
    print(f"Checked {total} half-table columns; the other columns follow by reflection.")
    print(f"Exact certificates from reflection and multiplication: {certificates}, doubled: {doubled}")
    print("1/2, 1/6, 1/12, 2/3, 15 | 45 OK")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--level", type=int)
    mode.add_argument("--through", type=int)
    mode.add_argument("--reduce", type=Fraction)
    args = parser.parse_args()
    if args.level is not None:
        if args.level < 1:
            parser.error("level must be positive")
        print(" ".join(map(str, table(args.level))))
    elif args.through is not None:
        for d in range(3, args.through+1):
            print(d, " ".join(map(str, layer(d))) or "-")
    elif args.reduce is not None:
        w, exponent = reduce_fraction(args.reduce)
        n, a = args.reduce.denominator, args.reduce.numerator
        rows = relations(n)
        e, coeffs = multiplier(n, a, w, rows, relation_lattice(rows))
        print(f"Gamma({args.reduce}) = A * pi^({exponent})",
              *(f"* Gamma({y})^({a})" for y, a in w.items()))
        print("A =", " * ".join(f"{k}^({v})" for k, v in coeffs.items()) or "1")
        print("Relation multiplier:", e)
    else:
        if not __debug__:
            raise RuntimeError("Run without -O to keep the checks enabled")
        verify()
