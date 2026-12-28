"""Finite checks for mixed-types.md and sparse-eh.md. Standard Python 3.10+.

All finite sampling identities use integer weights and fractions. The Fourier
comparison for actual prime powers is numerical. Pass --zeros for the extra
q=19 test with python-flint 0.9.0. No asymptotic estimates are certified.
"""
from collections import defaultdict
from cmath import exp
from fractions import Fraction as Rat
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb, log, perm, pi, sqrt


def polar(quadratic, f, h):
    return sum(phase * quadratic([a + phase * b for a, b in zip(f, h)]) / 4
               for phase in (1, 1j, -1, -1j))


def prime_powers(x):
    composite = set()
    for p in range(2, x + 1):
        if p in composite:
            continue
        composite.update(range(2 * p, x + 1, p))
        v = p
        while v <= x:
            yield v, log(p)
            v *= p


def check_prime_packets():
    f, h = [1 + 2j, -4j, 3], [3 - 1j, 2j, -1]
    assert polar(lambda a: sum((z * z.conjugate()).real for z in a), f, h) == sum(
        a * b.conjugate() for a, b in zip(f, h))
    worst = 0
    for q, generator in [(13, 2), (19, 2), (31, 3)]:
        g = q - 1
        residues = [pow(generator, t, q) for t in range(g)]
        assert len(set(residues)) == g
        chars = [{a: exp(2j * pi * j * t / g) for t, a in enumerate(residues)}
                 for j in range(g)]
        for y in (37, 128, 253):
            terms = list(prime_powers(y))
            z = [0j]
            for chi in chars[1:]:
                # On the two separated packets only oriented overlaps survive.
                # Compute the finite-place part of q, then polarize twice q.
                weights = [w * chi.get(n % q, 0j) for n, w in terms]

                def twice_finite(a):
                    return -2 * sum((c * a[0].conjugate() * b / sqrt(n)).real
                                    for (n, _), c, b in zip(terms, weights, a[1:]))

                high = [0] + [sqrt(n) for n, _ in terms]
                low = [1] + [0] * len(terms)
                value = -polar(twice_finite, high, low)
                assert abs(value - sum(weights)) < 1e-10
                z.append(value)
            counts = [sum(w for n, w in terms if n % q == a) for a in residues]
            direct = [v - sum(counts) / g for v in counts]
            fourier = [sum(c * chi[a].conjugate() for c, chi in zip(z, chars)) / g
                       for a in residues]
            err = max(abs(u - v) for u, v in zip(direct, fourier))
            assert err < 1e-10
            correlations = [sum(z[(k + j) % g] * z[k].conjugate() for k in range(g))
                            for j in range(g)]
            assert any(abs(x) > 1e-6 for x in correlations[1:])
            fourth = sum(x**4 for x in direct) / g
            mixed = sum(abs(x)**2 for x in correlations) / g**4
            rel = abs(mixed - fourth) / max(1, fourth)
            assert rel < 1e-11
            worst = max(worst, err, rel)
    print(f"Prime powers: 9 cases, largest class error or relative M4 error {worst:.3g}")


def check_zero_weights():
    # Toy ordinates only. Check conjugation, Gaussian phase and the null draw.
    heights = [-4.5, 0, 2.25, 2.25, 6.75]
    h = 0.2
    for y in (1, 17, 103):
        for sign in (-1, 1):
            roots = [0.5+sign*1j*t for t in heights]
            exact = -sum(exp(s*log(y) + h*h*s*s/2) / s for s in roots)
            weights = [exp(-h*h*s.imag**2/2).real / abs(s) for s in roots]
            for cap in (sum(weights), 10.0):
                assert sum(weights) <= cap
                mean = 0j
                for s, w in zip(roots, weights):
                    phase = abs(s)/s * exp(1j*s.imag*(log(y)+h*h/2))
                    assert abs(abs(phase)-1) < 1e-14
                    mean -= (w/cap) * sqrt(y) * cap * exp(h*h/8) * phase
                assert abs(exact-mean) < 1e-12
            if sign == -1:
                previous = exact
            else:
                assert abs(exact-previous.conjugate()) < 1e-13
    print("One-zero formula: 12 toy weighted averages, including repeated and central heights")


def check_idempotent():
    # Group algebra of C5 x C5: retain pairs (chi, inverse chi), chi != 1.
    group = list(product(range(5), repeat=2))
    e = {(x, y): Rat(4 if x == y else -1, 25) for x, y in group}
    for x, y in group:
        assert sum(e[a, b] * e[(x-a) % 5, (y-b) % 5] for a, b in group) == e[x, y]
    assert sum(e.values()) == 0
    assert 25 * e[0, 0] == 4
    print("Rational projector: 25 exact coefficients, rank 4")


def check_inertia():
    # S3 irreducibles: trivial, sign and the two-dimensional standard.
    identity = (0, 1, 2)
    group = list(permutations(identity))

    def mul(x, y):
        return tuple(x[y[i]] for i in identity)

    def irreps(x):
        fixed = sum(i == a for i, a in enumerate(x))
        return (1, -1 if fixed == 1 else 1, fixed - 1)

    def trace(v, x):
        return sum(a * b for a, b in zip(v, irreps(x)))

    def square(v):
        a, b, c = v
        return a*a + b*b + c*c, 2*a*b + c*c, 2*(a+b)*c + c*c

    cases = delayed = sharp = 0
    for inertia in ([identity], [identity, (1, 0, 2)],
                    [identity, (1, 2, 0), (2, 0, 1)], group):
        for phi in group:
            if {mul(phi, x) for x in inertia} != {mul(x, phi) for x in inertia}:
                continue
            for v in product(range(3), repeat=3):
                dim = trace(v, identity)
                if not dim:
                    continue
                m = dim - Rat(sum(trace(v, x) for x in inertia), len(inertia))
                assert m.denominator == 1
                power = identity
                values = []
                for k in range(1, dim + 1):
                    power = mul(power, phi)
                    coset = [mul(x, power) for x in inertia]
                    a = [trace(v, x) for x in coset]
                    first = Rat(sum(a), len(a))
                    fused = Rat(sum(trace(square(v), x) for x in coset), len(a))
                    variance = fused - first**2  # d^2 times the defect
                    assert variance == sum((x-first)**2 for x in a) / len(a)
                    values.append(variance)
                if m:
                    peak = max(values[:int(m)])
                    assert peak >= 1
                    delayed += values[0] == 0
                    sharp += peak == 1
                else:
                    assert not any(values)
                cases += 1
    assert sharp and delayed
    print(f"Inertia: {cases} cases, {delayed} delayed detections, {sharp} at the bound")


def grouped_check(H, j, k, r, mu):
    # Direct enumeration of ordered, disjoint groups, each of size k.
    def partitions(left, count):
        if not count:
            yield ()
            return
        for group in combinations(left, k):
            rest = tuple(x for x in left if x not in group)
            for tail in partitions(rest, count-1):
                yield (group,) + tail

    total = total2 = count = 0
    for groups in partitions(tuple(range(j)), r):
        value = sum(H.get(xs, 0) for xs in product(*groups))
        total += value
        total2 += value*value
        count += 1
    factor = Rat(perm(j, r), j**r * k**r)
    assert factor * Rat(total, count) == mu
    second = factor**2 * Rat(total2, count)

    # Independent calculation of the second moment in (11a).
    # Among all intersections a designated shared slot can only be a
    # same-position coincidence. Every subsequent cross collision is
    # an edge of a matching. Enumerate the alternating sum by size.
    stats = defaultdict(int)
    rows = [(xs, set(xs), w) for xs, w in H.items()]
    for xs, left, w in rows:
        for ys, right, v in rows:
            same = sum(a == b for a, b in zip(xs, ys))
            stats[same, len(left & right)] += w*v
    expanded = Rat(0)
    for s in range(r+1):
        p = Rat(1, k)**s * Rat(k-1, k)**(r-s)
        correction = Rat(perm(j, r)**2, j**s * perm(j, 2*r-s))
        for b in range(r-s+1):
            contribution = sum(v * comb(same, s) * comb(common-s, b)
                               for (same, common), v in stats.items() if same >= s)
            expanded += (-1)**b * p * correction * Rat(contribution, j**(2*r-s))
    assert expanded == second
    assert second > mu**2
    print(f"Disjoint groups: {count} partitions, exact matching expansion verified")


def survives(xs, g):
    return (sum(xs) % g == 0 and len({min(x, (-x) % g) for x in xs}) == len(xs)
            and all((2*x) % g for x in xs)
            and all((x+y) % g not in {1, g-1} for x, y in combinations(xs, 2))
            and (xs[0]-xs[1]+xs[2]) % g not in {0, 1, g-1})


def sampling(mixed):
    # Dual of a cyclic group, additive notation. Use only a few forbidden
    # rows because imposing every short relation empties very small examples.
    g, r, k = 18, 4, 2
    j, n = g // 2 + 1, r * k
    universe = range(j)
    orbit = [min(x, (-x) % g) for x in range(g)]

    def weight(column, x):
        c = column if mixed else 0
        a = orbit[x]
        re = (5*a + 3*c + 1) % 11 - 5
        im = (a*a + 2*c) % 7 - 3 if 2*x % g else 0
        return re, im if x == a else -im

    # Work with the unnormalised integer kernel H. The scale (J/g)^r
    # is restored when comparing with the character sum.
    parts = defaultdict(lambda: [0, 0])
    kept = 0
    for prefix in product(range(g), repeat=r-1):
        xs = prefix + ((-sum(prefix)) % g,)
        if not survives(xs, g):
            continue
        kept += 1
        u, v = 1, 0
        for pos, x in enumerate(xs):
            a, b = weight(pos, x)
            u, v = u*a - v*b, u*b + v*a
        out = parts[tuple(orbit[x] for x in xs)]
        out[0] += u
        out[1] += v
    assert kept == 912 and all(y == 0 for x, y in parts.values())
    H = {key: x for key, (x, _) in parts.items()}
    mu = Rat(sum(H.values()), j**r)
    assert mu
    scale = Rat(j, g)**r
    assert scale * mu == Rat(sum(H.values()), g**r)

    # Conditional kernel energies at all 2^r position sets. Recover the
    # orthogonal component energies by Boolean-lattice inversion.
    energies = {}
    projected = {}
    for s in range(r+1):
        for A in combinations(range(r), s):
            buckets = defaultdict(int)
            for key, value in H.items():
                buckets[tuple(key[i] for i in A)] += value
            norm = Rat(sum(v*v for v in buckets.values()), j**(2*r-s))
            projected[A] = norm
            energies[A] = norm - sum(v for B, v in energies.items() if set(B) < set(A))
            assert energies[A] >= 0
    assert energies[()] == mu**2
    var_iid = sum(v / k**len(A) for A, v in energies.items() if A)
    # Independently, two choices of positions in the empirical product
    # coincide in exactly a prescribed set A with this probability.
    overlap = sum(v * Rat(1, k)**len(A) * Rat(k-1, k)**(r-len(A))
                  for A, v in projected.items())
    assert overlap - mu**2 == var_iid

    @lru_cache(None)
    def finish(used, left):
        # Probability of exactly a prescribed final N-set containing the
        # used labels, after 'left' more draws and distinct-label completion.
        if not left:
            return Rat(1, comb(j-used, n-used))
        new = (n-used)*finish(used+1, left-1) if used < n else 0
        return (used*finish(used, left-1) + new) / j

    coupling = finish(r, n-r) * comb(j, n) / j**r
    assert coupling == Rat(perm(j, r), j**r * perm(n, r))
    sums = defaultdict(int)
    for key, value in H.items():
        sums[frozenset(key)] += value
    estimates = []
    for sample in combinations(universe, n):
        total = sum(sums[frozenset(key)] for key in combinations(sample, r))
        # Direct estimator from (6) and the conditional expectation agree.
        assert scale * coupling * total == Rat(perm(j, r)*total, g**r * perm(n, r))
        estimates.append(coupling * total)
    assert sum(estimates) / len(estimates) == mu
    var_subset = sum((x-mu)**2 for x in estimates) / len(estimates)
    assert 0 < var_subset < var_iid

    # Give each orbit one shared multiplier: either zero or two, equally
    # likely. Unlike resampling for each summand, the product of two terms
    # has mean multiplier 2^number_of_common_orbits.
    marked_total = marked_total2 = marked_count = 0
    for sample in combinations(universe, n):
        for size in range(n+1):
            for active in combinations(sample, size):
                a = 2**r * sum(sums.get(frozenset(key), 0)
                               for key in combinations(active, r))
                marked_total += a
                marked_total2 += a*a
                marked_count += 1
    assert coupling * Rat(marked_total, marked_count) == mu
    predicted = Rat(0)
    for A, u in sums.items():
        for B, v in sums.items():
            size = len(A | B)
            inclusion = Rat(perm(n, size), perm(j, size))
            predicted += u*v * inclusion * 2**len(A & B)
    assert predicted == Rat(marked_total2, marked_count)
    assert coupling**2 * predicted > var_subset + mu**2
    print(f"Shared random multipliers: {marked_count} marked subsets, exact second moment verified")
    grouped_check(H, j, k, r, mu)
    label = "different columns" if mixed else "equal columns"
    print(f"Sampling ({label}): {kept} tuples, {len(energies)} projections, "
          f"{len(estimates)} subsets, Z={scale*mu}, variance ratio={float(var_subset/var_iid):.6g}")


def real_zeros():
    """Numerical follow-up to Elliott–Halberstam/verify.py in this library.

    Count by the completed-function argument principle, then exhaust this
    integer by sign changes. Rounding to complex doubles takes place only
    in the subsequent finite sums, without a claim of interval accuracy.
    """
    from flint import acb, arb, ctx, dirichlet_char
    from math import ceil, erf, prod
    ctx.prec = 96
    t, width, y, q = 18.75, 0.38, 1024, 19

    def ordinates(chi):
        # On Re(s)=2 the Euler series has real part >= 2-zeta(2)>0.
        # Verify positive real part on both remaining horizontal half-segments.
        for ordinate in (t, -t):
            pending = [(0.5, 2.0)]
            while pending:
                a, b = pending.pop()
                mid = (a+b)/2
                box = acb(arb(mid, (b-a)/2), ordinate)
                if not chi.l_function(box).real > 0:
                    assert b-a > 2**-20, "horizontal argument unresolved"
                    pending.extend([(a, mid), (mid, b)])
        upper = acb(0.5, t)
        change = t*(arb(q)/arb.pi()).log() + 2*((upper+chi.parity())/2).lgamma().imag
        change += chi.l_function(upper).arg() - chi.l_function(upper.conjugate()).arg()
        count = (change/arb.pi()).unique_fmpz()
        assert count is not None

        def sign(x):
            value = chi.hardy_z(x).real
            assert value > 0 or value < 0
            return value > 0

        brackets = []
        left, s = -t, sign(-t)
        for j in range(1, int(32*t)+1):
            right = j/16 - t
            u = sign(right)
            if u != s:
                brackets.append((left, right, s))
            left, s = right, u
        assert len(brackets) == int(count), (len(brackets), count)
        result = []
        for a, b, sa in brackets:
            for _ in range(36):
                mid = (a+b)/2
                if sign(mid) == sa:
                    a = mid
                else:
                    b = mid
            result.append((a+b)/2)
        return result

    def probability(n):
        v = log(y/n)
        scale = width*sqrt(2)
        return (erf(v/scale) - erf((v-log(2))/scale))/2

    classes = [0.] * q
    for n, w in prime_powers(ceil(y*exp(11*width).real)):
        classes[n % q] += w*probability(n)
    direct, spectral, counts = {}, {}, []
    worst = 0.
    for k in range(1, 9):
        chi = dirichlet_char(q, pow(2, k, q))
        assert chi.is_primitive() and chi.chi_exponent(2) == k
        gamma = ordinates(chi)
        counts.append(len(gamma))
        rho = [0.5 + 1j*u for u in gamma]
        mass = [exp(-width**2*u**2/2).real/abs(s) for s, u in zip(rho, gamma)]
        norm = sum(mass)

        def single(s, endpoint):
            phase = abs(s)/s * exp(1j*s.imag*(log(endpoint)+width**2/2))
            return -sqrt(endpoint)*norm*exp(width**2/8)*phase

        average = sum(w/norm*(single(s, y)-single(s, y/2)) for w, s in zip(mass, rho))
        zero_sum = -sum(exp(s*log(y)+width**2*s*s/2)*(1-2**(-s))/s for s in rho)
        assert abs(average-zero_sum) < 1e-11
        # Trivial residues at 0,-1,-2,-3 on shifting the contour to -7/2.
        residue = -log(2) if chi.parity() == 0 else 0
        residue -= sum(y**(-m)*(2**m-1)*exp(width**2*m*m/2).real/m
                       for m in range(1, 4) if m % 2 == chi.parity())
        spectral[k] = average+residue
        direct[k] = sum(classes[pow(2, e, q)]*exp(2j*pi*k*e/18) for e in range(18))
        worst = max(worst, abs(spectral[k]-direct[k]))
        spectral[18-k], direct[18-k] = spectral[k].conjugate(), direct[k].conjugate()

    tuples = [v for v in product(direct, repeat=4) if survives(v, 18)]
    assert len(tuples) == 912

    def moment(values):
        return sum(prod(values[x] for x in xs) for xs in tuples) / 18**4

    a, b = moment(spectral), moment(direct)
    print(f"q=19: counts {counts}, total {sum(counts)} in eight directions; "
          f"largest column error {worst:.4g}")
    print(f"Mixed moment: zeros {a.real:.13g}, primes {b.real:.13g}, "
          f"absolute error {abs(a-b):.4g}")
    assert worst < 1e-8 and abs(a-b) < 1e-8


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zeros", action="store_true", help="also run the python-flint check")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use Python without -O to enable the assertions.")
    check_prime_packets()
    check_zero_weights()
    check_idempotent()
    check_inertia()
    sampling(False)
    sampling(True)
    if args.zeros:
        real_zeros()
