"""Rational moment and finite convolution checks for XLII--XLVIII. Python >=3.10."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, factorial, fsum, gcd, isclose, isqrt, lcm, log, prod
from decimal import Decimal, localcontext

if not __debug__:
    raise RuntimeError("Keep assertions enabled.")


@cache
def subsets(parts):
    """Select a subset of a labelled monomial, grouping equal exponents."""
    freq = Counter(parts)
    keys = tuple(freq)
    result = []
    for choices in product(*(range(freq[k]+1) for k in keys)):
        count = prod(comb(freq[k], t) for k, t in zip(keys, choices))
        left = tuple(j for j, t in zip(keys, choices) for _ in range(freq[j]-t))
        chosen = sum(parts)-sum(left)
        result.append((left, chosen, sum(choices), count))
    return result


@cache
def partition_sum(parts):
    # Condition on the block containing the first labelled position.
    if not parts:
        return 1
    return sum(c*factorial(parts[0]+j-1)*partition_sum(left)
               for left, j, _, c in subsets(parts[1:]))


@cache
def moment(parts):
    return F(partition_sum(parts), factorial(sum(parts)+1))


def pairing(f, g):
    return sum(u*v*moment(tuple(sorted(i+j)))
               for i, u in f.items() for j, v in g.items())


def next_polynomial(poly):
    """The operator K at endpoint 1, in power-sum coordinates."""
    out = defaultdict(F)
    for parts, coeff in poly.items():
        for left, degree, size, mult in subsets(parts):
            n = degree+1
            if size:
                out[tuple(sorted(left+(n,)))] -= (-1)**size * coeff * mult
            for i in range(n+1):
                out[(1,)*i+left] -= coeff*mult*F((-1)**i*comb(n, i), n)
    return {key: val for key, val in out.items() if val}


def evaluate(poly, points):
    return sum(coeff * prod(sum(x**j for x in points) for j in parts)
               for parts, coeff in poly.items())


def check_operator(f, kf):
    # Exact integration of the insertion term by polynomial interpolation.
    for x in ((), (F(1, 5),), (F(1, 7), F(2, 9), F(1, 4))):
        h = 1-sum(x)
        d = max(map(sum, f))
        nodes = [h*F(i+1, d+2) for i in range(d+1)]
        integral = F(0)
        for j, u in enumerate(nodes):
            basis = [F(1)]
            for i, v in enumerate(nodes):
                if i != j:
                    new = [F(0)]*(len(basis)+1)
                    for k, b in enumerate(basis):
                        new[k] -= v*b/(u-v)
                        new[k+1] += b/(u-v)
                    basis = new
            area = sum(b*h**(k+1)/(k+1) for k, b in enumerate(basis))
            integral += area*evaluate(f, x+(u,))
        diff = sum(t*(evaluate(f, x)-evaluate(f, x[:i]+x[i+1:]))
                   for i, t in enumerate(x))
        assert diff-integral == evaluate(kf, x)


def dec(x):
    with localcontext() as ctx:
        ctx.prec = 19
        return str(Decimal(x.numerator)/Decimal(x.denominator))


def bounds(r=10):
    alpha = F(1, 4)
    seq = [{(): F(1)}]
    for i in range(r):
        result = next_polynomial(seq[-1])
        if i < 6:
            check_operator(seq[-1], result)
        seq.append(result)
    a = []
    for j in range(2*r+1):
        q = j//2
        v = pairing(seq[q], seq[j-q])
        if j <= r:
            assert v == pairing(seq[0], seq[j])
        a.append(alpha**(j+1)*v)
    assert a[0] == alpha and a[1] == -alpha**2/2 and a[2] == alpha**3/3
    assert 0 < a[-1] <= alpha*(2*alpha)**(2*r)
    print("first moments", *(str(v) for v in a[:7]))
    print("even moment", 2*r, dec(a[-1]))
    core = sum(a[:-1])
    lo, hi = core+F(2, 3)*a[-1], core+2*a[-1]
    assert 0 < lo < hi < 1
    print("inverse", dec(lo), dec(hi))
    print("total", dec(1/hi), dec(1/lo))
    print("ratio", dec(1/(1-lo)), dec(1/(1-hi)))
    # A finite explicit test vector: f = 1+K1+...+K^(r-1)1.
    s = sum(a[:r])
    c = (s-sum(a[r:2*r]))/(s*s)
    assert c >= 1/hi
    print("polynomial", r-1, "total", dec(c), "ratio", dec(c/(c-1)))
    if r == 10:
        # The printed decimals are for display only. Test every bound as a rational.
        assert F("1.49918e-15") < a[-1] < F("1.49919e-15")
        assert F("0.2234191161374458") < lo < hi < F("0.2234191161374479")
        assert F("4.47589274046182") < 1/hi < 1/lo < F("4.47589274046187")
        assert F("1.28769587402950") < 1/(1-lo) < 1/(1-hi) < F("1.28769587402952")
        assert F("4.47589274046188") < c < F("4.47589274046189")
        assert c/(c-1) > F("1.28769587402950")
        assert c-F("1.28769")*(c-1) > F("0.00002041")
        assert 1/hi-4 > F("0.47589")
        # log(4/3) = sum 4^(-j)/j. Bound the remaining geometric tail.
        old = sum(F(1, 4**j*j) for j in range(1, 24))
        assert 1+old+F(1, 3*24*4**23) < 1/(1-lo)
    return seq[:r]


def finite_layers():
    """Certified integrals and delay-equation bounds for XLVII."""
    # R'(t) = R(t-1)/t. Round outward to integers in units 10^(-15).
    grid, unit = 50000, 10**15
    low = [unit]*(grid+1)
    high = [unit]*(grid+1)
    for j in range(grid, 9*grid):
        low.append(low[j]+low[j-grid]//(j+1))
        high.append(high[j]+(high[j+1-grid]+j-1)//j)

    def enclosure(t):
        j = grid*t
        return F(low[int(j)], unit), F(high[-(-j//1)], unit)

    def ln_bounds(x):
        v = (x-1)/(x+1)
        assert 0 < v < 1
        u = 2*sum(v**(2*j+1)/(2*j+1) for j in range(32))
        return u, u+2*v**65/(65*(1-v*v))

    for a, theta, ratio, margin in (
            (F("0.13"), F(1, 2), F("1.26"), F("0.001")),
            (F("0.154"), F(4, 7), F("1.318"), F("0.001"))):
        x, y = enclosure(1/a-1)
        bound = 2/theta*ln_bounds(theta/a-1)[0]
        print("rough", a, "A, V limits, gap", dec(bound),
              dec(x-1), dec(y-1), dec(bound-ratio*(y-1)))
        assert bound-ratio*(y-1) > margin

    def simpson(fun, a, b):
        return (b-a)*(fun(a)+4*fun((a+b)/2)+fun(b))/6

    zero, eta, beta = F(0), F(1, 10), F(1, 5)
    def f(t):
        return (F(3, 2)-t/beta)/beta

    def cost(v):
        bulk = simpson(lambda t: (1-t)*(v/beta**2)**2, zero, beta-v)
        edge = simpson(lambda t: (1-t)*f(t)**2, beta-v, beta)
        return bulk+edge+simpson(f, zero, v)**2

    # cost(v) is a polynomial of degree <= 4, with constant term zero.
    loss = simpson(lambda v: cost(v)/v if v else (1-beta)*f(beta)**2,
                   zero, eta)
    c = 1+simpson(lambda t: (1-eta-t)*f(t)**2, zero, beta)
    r7, r9 = enclosure(7)[0], enclosure(9)[1]
    lo, hi = ln_bounds(F(2))
    # g=1-3x/4+x^2/8, so (2g-g^2)/x=1/x-9x/16+3x^2/16-x^3/64.
    i = hi-F(9, 16)
    j = lo-F(9, 16)*F(3, 2)+F(3, 16)*F(7, 3)-F(15, 256)
    assert i > 0 and j-i*i > 0
    v = r9-1-r7*(j-i*i)
    print("rough 1/10 C, loss, R7 lower, R9 upper, V upper, gap",
          c, loss, dec(r7), dec(r9), dec(v), dec(c-loss-F("1.1")*v))
    assert c == F(11, 2) and c-loss > F("4.0503")
    assert v < F("3.667") and c-loss-F("1.1")*v > F("0.016")


def factor(n):
    out = {}
    p = 2
    while p*p <= n:
        while n % p == 0:
            n //= p
            out[p] = out.get(p, 0)+1
        p += 1
    if n > 1:
        out[n] = 1
    return out


def phi(n):
    return prod((p-1)*p**(a-1) for p, a in factor(n).items())


def support(z, h):
    return {d: tuple(factor(d)) for d in range(1, z+1)
            if gcd(d, h) == 1 and all(e == 1 for e in factor(d).values())}


def coefficients(rows, f):
    # Expand sum f(r) u_r as sum of divisibility tests. Then square.
    linear = {}
    for d, factors in rows.items():
        pref = prod(-F(p-1, p-2) for p in factors)
        linear[d] = pref*sum(f[r]*prod(F(1, p-2) for p in ps if d % p)
                             for r, ps in rows.items() if r % d == 0)
    c = defaultdict(F)
    for d, a in linear.items():
        for e, b in linear.items():
            c[lcm(d, e)] += a*b
    return dict(c)


def finite_check():
    n0 = 4096
    facts = [None]+[factor(n) for n in range(1, n0+1)]
    divisors = [[] for _ in range(n0+1)]
    for d in range(1, n0+1):
        for n in range(d, n0+1, d):
            divisors[n].append(d)
    log_terms = repeated = 0
    for h in (2, 6, 70, 210):
        rows = support(37, h)
        k = {d: prod(F(1, p-2) for p in ps) for d, ps in rows.items()}
        f = {d: F((5*d+3) % 17-7, d+1) for d in rows}
        norm = sum(k[d]*f[d] for d in rows)
        f = {d: v/norm for d, v in f.items()}
        c = coefficients(rows, f)
        assert c[1] == 1
        q = sum(v/phi(d) for d, v in c.items())
        assert q == sum(k[d]*f[d]**2 for d in rows)
        for s in [s for s, ps in rows.items() if len(ps) == 1]+[41]:
            q_s = sum(v/phi(d) for d, v in c.items() if not d % s)
            diag = sum(k[r]*(1-F(1, s-2))*f[r]**2 for r in rows if r % s == 0)
            off = sum(k[r]*f[r]*f[r//s] for r in rows if r % s == 0)
            assert q_s == diag-2*off and abs(q_s) <= q
            log_terms += 1
            for j in (1, 2, 3):
                assert sum(v/phi(d*s**j) for d, v in c.items()) == (q-F(q_s, s))/phi(s**j)
                repeated += 1
        weights = [sum((c[d] for d in ds if d in c), F(0)) for ds in divisors]
        for n in range(1, n0+1):
            if n <= 150:
                val = sum(f[r]*prod(-1 if n % p == 0 else F(1, p-2) for p in ps)
                          for r, ps in rows.items())
                assert val**2 == weights[n]
            assert weights[n] >= 0
            # Both sides as formal sums of log(prime), without floating point.
            lhs, rhs = defaultdict(F), defaultdict(F)
            for d in divisors[n]:
                if len(facts[d]) == 1:
                    lhs[next(iter(facts[d]))] += weights[n//d]
                if d in c:
                    for p, j in facts[n//d].items():
                        rhs[p] += j*c[d]
            assert all(lhs[p] == rhs[p] for p in facts[n])
    print("formal convolutions", n0*4, "operator entries", log_terms,
          "prime powers", repeated)


def rough_check():
    # Check the four products of local factors against a full period in XLV.
    small, large = 30, 2310
    den = lcm(phi(small), phi(large))
    def scaled(x):
        return (large*(den//phi(large))*(gcd(x, large) == 1)
                -small*(den//phi(small))*(gcd(x, small) == 1))
    cases = 0
    for nu in (2, 6, 10):
        arrays = {d: [scaled(nu+d*t) for t in range(large)] for d in range(1, 14)}
        for d, e in product(arrays, repeat=2):
            v = F(sum(x*y for x, y in zip(arrays[d], arrays[e])), large*den**2)
            total = 0
            for r, s in product((small, large), repeat=2):
                term = F(r*s, phi(r)*phi(s))
                for p in (2, 3, 5, 7, 11):
                    good = sum(bool(((r % p) or ((nu+d*t) % p))
                                    and ((s % p) or ((nu+e*t) % p))) for t in range(p))
                    term *= F(good, p)
                total += term if r == s else -term
            assert v == total
            cases += 1
    print("complete-period comparisons", cases)


def box_check():
    # Local calculation in XLVIII, including nonunits and nonsquarefree moduli.
    def ramanujan(divs, x):
        return sum((-1)**len(ps)*d for d, ps in divs
                   if x % d == 0)

    local_tests = projection_tests = 0
    for r in range(1, 61):
        divs = [(r//q, tuple(factor(q))) for q in range(1, r+1)
                if r % q == 0 and all(e == 1 for e in factor(q).values())]
        cr = [ramanujan(divs, t) for t in range(r)]
        units = [t for t in range(r) if gcd(t, r) == 1]
        for h in (-30, -2, 2, 6, 70, 210):
            for b in range(1, 25):
                assert sum(cr[(h+b*t) % r] for t in units) == cr[h % r]*cr[b % r]
                local_tests += 1

    rows = support(75, 2)
    f = {r: F((7*r+4) % 19-7, r+2) for r in rows}
    k = {r: prod(F(1, p-2) for p in ps) for r, ps in rows.items()}
    for b in range(1, 180, 2):
        u = {r: prod(-1 if b % p == 0 else k[p] for p in ps)
             for r, ps in rows.items()}
        jd = {d: sum(f[d*r]*ur for r, ur in u.items() if d*r in rows)
              for d in rows}
        for h in (2, 6, 18, 30, 42, 70, 210, 330, 2310):
            if gcd(b, h) != 1:
                continue
            direct = sum(f[r]*u[r] for r in rows if gcd(r, h) == 1)
            expanded = sum((-1)**len(rows[d])*k[d]*jd[d] for d in rows
                           if h % d == 0)
            assert direct == expanded
            projection_tests += 1
    print("Ramanujan sums", local_tests, "target-dependent weights", projection_tests)


def sieve(limit):
    marked = bytearray(b"\x01")*(limit+1)
    marked[0:2] = bytes(2)
    for p in range(2, isqrt(limit)+1):
        if marked[p]:
            marked[p*p::p] = bytes(limit//p-p+1)
    return marked


def trial(seq, prime, sigma, x):
    # Toy cutoffs for finite ranges. The asymptotic Z would be below one.
    h = 2 if sigma == 1 else 3*x
    z = isqrt(isqrt(x))
    y = next(j for j in range(1, x) if (j+1)**6 > x)
    limit = 2*x//y
    rows = support(z, h)
    f = {}
    for r, ps in rows.items():
        coords = tuple(log(p)/log(x) for p in ps)
        f[r] = fsum(float(evaluate(poly, tuple(4*v for v in coords)))/4**j
                    for j, poly in enumerate(seq))
    norm = fsum(f[r]*prod(1/(p-2) for p in ps) for r, ps in rows.items())
    f = {r: v/norm for r, v in f.items()}
    coeff = coefficients(rows, f)
    weight = [0.0]*(limit+1)
    for d, c in coeff.items():
        for b in range(d, limit+1, d):
            weight[b] += float(c)
    assert abs(weight[1]-1) < 1e-12 and min(weight) > -1e-10
    local = [1.0]*(limit+1)
    for s in range(3, limit+1, 2):
        if prime[s] and h % s:
            for b in range(s, limit+1, s):
                local[b] *= (s-1)/(s-2)
    base = prod((s/(s-1) if h % s == 0 else 1-1/(s-1)**2)
                for s in range(2, len(prime)) if prime[s])
    scale = x*base
    diag = actual = reference = actual7 = reference7 = 0.0
    for b in range(1, limit+1):
        if gcd(b, h) != 1:
            continue
        left, right = max(y, x//b), 2*x//b
        value = fsum(log(p)*log(h+sigma*b*p)
                     for p in range(left+1, right+1)
                     if prime[p] and prime[h+sigma*b*p])
        if b == 1:
            diag = value
            continue
        main = max(0.0, (2*x)/b-max(x/b, y))*base*local[b]
        actual += value*weight[b]
        reference += main*weight[b]
        if gcd(b, 210) == 1:
            actual7 += value*weight[b]
            reference7 += main*weight[b]
    # Independent summation: fix p and visit its multiples n first.
    via_n = 0.0
    qs = [j for j in range(y+1, 2*x+1) if prime[j]]
    for p in qs:
        for n in range((x//p+1)*p, 2*x+1, p):
            if prime[h+sigma*n]:
                via_n += log(p)*log(h+sigma*n)*weight[n//p]
    assert isclose(via_n, diag+actual, rel_tol=2e-10)
    print("diff" if sigma == 1 else "sum", x, "Z,Y", z, y,
          "T/S V/S U/V (T+U-S-V)/S U7/V7",
          *(f"{t:.6f}" for t in (diag/scale, reference/scale, actual/reference,
            (diag+actual-scale-reference)/scale, actual7/reference7)))


if __name__ == "__main__":
    polys = bounds()
    finite_layers()
    finite_check()
    rough_check()
    box_check()
    primes = sieve(3*2**20+2)
    for power in (14, 17, 20):
        for direction in (1, -1):
            trial(polys, primes, direction, 1 << power)
