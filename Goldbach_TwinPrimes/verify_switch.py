"""Checks for divisor reflection XI-XIII. Run with python -B verify_switch.py.
The integral certificates use integers and fractions only. The optional --powers
experiments use NumPy and verify_reflection.py in the same directory.
"""

from argparse import ArgumentParser
from fractions import Fraction as Q
from math import gcd, isqrt, log

N = 360000
SCALE = 10**20
TERMS = 36
A, B = Q(1687, 10000), Q(2335, 10000)
TWIN = Q(2736, 10000)
WINDOW, END = Q(21, 100), Q(469, 1000)


def ceildiv(a, b):
    return -(-a // b)


def logs(u, v):
    """Outward integer bounds for SCALE * log(u/v) on [1,3]."""
    assert 0 < v <= u <= 3*v
    p, q = u-v, u+v
    y = SCALE*p // q
    total = 0
    for j in range(TERMS):
        total += (2*y) // (2*j+1)
        y = y*(p*p) // (q*q)
    # Each y has error < 4/3 in scaled units. Each term loses < 4.
    # Tail <= 2*(1/2)^(2*TERMS+1)/((2*TERMS+1)*(1-1/4)).
    assert 8*SCALE < 3*(2*TERMS+1)*2**(2*TERMS+1)
    return total, total + 4*TERMS + 1


def logq(x, upper=False):
    return Q(logs(x.numerator, x.denominator)[int(upper)], SCALE)


def grid(x):
    assert (N*x).denominator == 1
    return int(N*x)


def upstep(y, i):
    """SCALE * [y/SCALE] * dx/(x*(1-x)) rounded up at x=i/N."""
    return ceildiv(y*N, i*(N-i))


def show(x):
    # Format a rational by rounding down, including for negative numbers.
    y = (10**10*x.numerator)//x.denominator
    return ('-' if y < 0 else '') + f'{abs(y)//10**10}.{abs(y)%10**10:010d}'


def certify():
    a, b = grid(A), grid(B)
    assert Q(1, 6) < A < B < Q(1, 4) and A+4*B > 1 and A+3*B < 1
    assert 1 < (Q(1, 2)-B)/A < (Q(1, 2)-A)/A < 2
    assert 2 < Q(1, 2)/A < 4
    assert Q(1, 5) < WINDOW < Q(1, 4) < TWIN < Q(2, 7)
    assert N % 12 == 0
    # J(i/N) from above. J(t) vanishes at and beyond 1/3.
    j = [0]*(N+1)
    for i in range(N//3-1, grid(WINDOW)-1, -1):
        j[i] = j[i+1]+upstep(logs(N-2*i, i)[1], i)

    def four(start):
        return sum(upstep(j[i*N//(N-i)], i)
                   for i in range(start, N//4))

    j30 = Q(j[b], SCALE)
    j31 = Q(sum(upstep(logs(N-i-b, b)[1], i) for i in range(a, b)), SCALE)
    j40 = Q(four(b), SCALE)
    j41 = Q(sum(upstep(j[b*N//(N-i)], i) for i in range(a, b)), SCALE)
    base = 2*logq(Q(1, 2)/A-1)+2*logq(Q(1, 2)/B-1)
    gold = base-4*j30-2*j31-4*j40-2*j41
    print('upper bounds in units of 1e-20 for J30,J31,J40,J41:')
    print(*(int(x*SCALE) for x in (j30, j31, j40, j41)))
    print('uniform: base>=', show(base), 'gamma>=', show(gold))
    assert gold > Q(3, 10000)

    def fixed(t, end):
        i = grid(t)
        assert 2 < Q(4, 7)/t < 4
        lead = Q(7, 2)*logq(Q(4, 7)/t-1)
        cost = 4*Q(j[i]+four(i), SCALE)
        loss = 4*logq((1-end)/end, upper=True)
        val = lead-cost-loss
        print('fixed:', t, end, 'base>=', show(lead), 'gamma>=', show(val))
        return val

    assert fixed(TWIN, Q(1, 2)) > Q(1, 1000)
    assert fixed(WINDOW, END) > Q(8, 1000)
    # Central triples. The integrand to the left of 1/4 increases.
    # The one defining J decreases, so right endpoints bound it below.
    quarter = N//4
    jlo = sum(logs(N-2*i, i)[0]*N//(i*(N-i))
              for i in range(quarter+1, N//3+1))
    for t in (Q(1384, 10000), Q(1386, 10000)):
        rho_lo = jlo + sum(logs(N, N-2*i)[0]*N//(i*(N-i))
                           for i in range(grid(t), quarter))
        rho_hi = j[quarter] + sum(upstep(logs(N, N-2*i)[1], i)
                                  for i in range(grid(t)+1, quarter+1))
        print('rho', t, 'bounds scaled by 1e20:', rho_lo, rho_hi)
        assert rho_lo < rho_hi
        if t == Q(1384, 10000):
            assert 2*rho_lo > SCALE
        else:
            assert 2*rho_hi < SCALE
    # Sufficient thresholds for the centered correlation, using strict bounds.
    for t, gamma, delta in [(A, Q(3, 10000), Q(18, 10**5)),
                            (TWIN, Q(1, 1000), Q(1, 1000))]:
        nu = logq(Q(2)) + logq((1-t)/(2*t))
        nu_hi = logq(Q(2), True) + logq((1-t)/(2*t), True)
        assert delta*nu_hi < gamma
        print('nu>=', show(nu), 'conditional T/S before o(1) >=',
              show((gamma-delta*nu_hi)/(1+nu_hi)))


def check_divisors(x, spf, omega, mu, residual):
    """Check XI (5) with integers, independently of the prefix sums."""
    checked = 0
    for n in range(x+1, 2*x+3):
        if not mu[n] or not 2 <= omega[n] <= 5:
            continue
        r = n
        while spf[r] != r:
            r //= int(spf[r])
        f = n//r
        ds = [d for d in range(1, isqrt(f)+1) if f % d == 0]
        ds += [f//d for d in ds if d*d != f]
        val = sum(int(mu[d])*(int(r*f > d*d)-int(r*d*d < f)) for d in ds)
        assert val == residual[n]
        assert val == 0 or r < f
        if omega[n] == 3:
            assert val == (-2 if r < f else 0)
        checked += 1
    print('checked XI (5):', checked)


def rectangle(x, tables, residual, cuts, levels):
    """Both variables range over (X,2X]. Exact sum over all even targets."""
    spf, omega, mu = tables
    ids = np.arange(x+1, 2*x+1, dtype=np.int64)
    primes = ids[spf[ids] == ids]
    total = np.log(primes).sum()
    triples = ids[(omega[ids] == 3) & (residual[ids] == -2)]
    assert np.all(mu[triples] == -1)
    for t in levels:
        part = triples[spf[triples] > np.searchsorted(cuts[t], triples, side='right')]
        assert np.all(part % 2 == 1)
        print(f'  rectangle {t}: {len(part)} rows, 1-2B/P={1-2*np.log(part).sum()/total:.7f}')


def experiment(x, sigma, tables, central, cuts):
    spf, omega, mu = tables
    z, on, residual = central
    h = 2 if sigma == 1 else 3*x
    a = TWIN if sigma == 1 else A
    nu = log(float((1-a)/a))
    s = x*ref.singular(h)
    ns = np.arange(x+1, 2*x+1, dtype=np.int64)
    ms = h+sigma*ns
    good = (np.gcd(ns, h) == 1) & (mu[ns] != 0) & (mu[ms] != 0)
    n, m = ns[good], ms[good]
    weight = np.log(n)*np.log(m)/s
    pn, pm = (spf[n] == n).astype(np.int32), (spf[m] == m).astype(np.int32)
    en, em = residual[n], residual[m]
    assert np.array_equal(en+pn, on[n]) and np.array_equal(em+pm, on[m])
    neg = np.where(omega[n] <= 5, np.maximum(-en, 0), 0)
    rem = en+neg
    assert np.all(omega[n[rem != 0]] >= 5)
    assert np.all(omega[m[em != 0]] >= 3)

    def mass(v):
        return float((weight*v).sum())

    def above(t):
        return spf[m] > np.searchsorted(cuts[t], m, side='right')

    d = ((omega[m] == 2) & above(a)).astype(np.int32)
    pcount, dcount = int((pn*pm).sum()), int((pn*d).sum())
    if x == 4096:
        counts = [0, 0, 0]
        for u in range(x+1, 2*x+1):
            v = h+sigma*u
            if gcd(u, v) == 1 and ref.trial_class(u, a) == 0:
                counts[ref.trial_class(v, a)] += 1
        assert counts[:2] == [pcount, dcount]
    t, pd = mass(pn*pm), mass(pn*d)
    v, corr = mass(pn*(pm+d)), mass(pn*(pm-d/nu))
    assert abs(v+nu*corr-(1+nu)*t) < 1e-10
    comp = mass(en*(em-d))
    err = mass(on[n]*on[m]-pn*on[m]-on[n]*pm-on[n]*d)
    assert abs(comp-v-err) < 1e-10
    row = mass(-neg*em)
    charge = mass(neg*pm)
    assert abs(row-charge+mass(neg*on[m])) < 1e-10
    assert abs(row+mass(rem*em)-mass(en*em)) < 1e-10
    print(f'X={x} h={h} z={z} PP={pcount} PD={dcount}')
    print(f'  T={t:.7f} PD={pd:.7f} V={v:.7f} C={corr:.7f} comp={comp:.7f}')
    print(f'  row={row:.7f} charge={charge:.7f} RE={mass(rem*em):.7f} EE={mass(en*em):.7f}')
    if sigma == 1:
        # For squarefree semiprimes equality p=m^END is impossible.
        window = (omega[m] == 2) & above(WINDOW) & ~above(END)
        print('  PD-window=', int((pn*window).sum()))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Use Python without -O to run assertions.')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--powers', type=int, nargs='+', default=[])
    args = parser.parse_args()
    certify()
    if args.powers:
        import numpy as np
        import verify_reflection as ref
        ref.np = np
        assert min(args.powers) >= 11
        top = 2**(max(args.powers)+1)+2
        tables = ref.sieve(top)
        levels = (Q(1, 10), Q(277, 2000), Q(9, 50))
        cuts = {t: ref.cutoffs(t, top) for t in (A, TWIN, WINDOW, END, *levels)}
        for k in args.powers:
            x = 2**k
            central = ref.prefix_values(x, tables[2], tables[0], tables[1])
            if k <= 15:
                check_divisors(x, *tables, central[2])
            rectangle(x, tables, central[2], cuts, levels)
            for sigma in (1, -1):
                experiment(x, sigma, tables, central, cuts)
