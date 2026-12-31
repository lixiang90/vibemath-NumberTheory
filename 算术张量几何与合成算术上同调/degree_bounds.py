"""Outward integer bounds for the degree separation notes. Python 3.10+."""
from array import array
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter

N, L, T = 10000, 10**12, 10**18


def up(a, b):
    return (a+b-1)//b


@lru_cache(None)
def log_lower(a, b):
    """Return L times a lower bound for log(a/b)."""
    assert a >= b > 0
    x, y = a-b, a+b
    t, total = L*x//y, 0
    for i in range(1, 160, 2):
        total += t//i
        t = t*x*x//(y*y)
        if not t:
            break
    return 2*total


def make_upper():
    # b_j integrates b_{j-1}(t-1)/(t-1), increasing numerator.
    m = 10*N
    b = [None, array("q", [0])*N+array("q", [L])*(m+1-N)]
    for j in range(2, 11):
        row = array("q", [0])*(m+1)
        for i in range(j*N+1, m+1):
            row[i] = row[i-1]+up(b[-1][i-N], i-1-N)
        b.append(row)
    return b


B = make_upper()


def upper(j, a, b):
    assert a <= 10*b
    return B[j][up(a*N, b)]


def left(i, v, x):
    # A lower and C upper, multiplied by L
    assert 0 < i < v < N//3 and 0 < 2*x < N-v
    assert N//2-v > x
    A = N*log_lower(N-v-x, x)//(N-i)
    C = up(2*N*sum(upper(j, N//2-i, x) for j in range(1, 10, 2)), N//2-v)
    return A, C


def right(r, s, y):
    # F lower, E and E_odd upper, multiplied by L
    assert 0 < r < s <= y and N//2-s > 2*y
    F = 2*N*log_lower(N//2-s-y, y)//(N//2-r)
    E = up(N*(L+sum(upper(j, N-r, y) for j in range(4, 11))), N-s)
    O = up(N*sum(upper(j, N-r, y) for j in (4, 6, 8, 10)), N-s)
    return F, E, O


def marked():
    # multiplicity two in the left tag is paid for only in the final count
    T0 = log_lower(2078, 2070)*log_lower(119, 118)
    for x in (840, 1000):
        a, c = left(2070, 2078, x)
        f, e, _ = right(1180, 1190, 1200)
        delta = a*f-c*e
        assert delta*100 > (96 if x == 840 else 38)*L**2
        assert T0*delta*10**6 > (15 if x == 840 else 6)*2*L**4
        print("tag and gain", x, delta*10**6//L**2, "per million,",
              T0*delta*T//(2*L**4), "per 10^18")
    a, c = left(2070, 2078, 2078)
    f, e, o = right(1180, 1190, 1760)
    assert a*f*100 > 104*L**2 and c*o*1000 < 119*L**2
    assert 119*1000 < 115*1040
    assert (12*a*f-100*c*o)*T0*10**8 > 19*100*L**4
    print("parity mass in millionths", a*f*10**6//L**2,
          up(c*o*10**6, L**2), up(c*o*10**6, a*f))
    print("margin under 12 percent in units of U times 10^18",
          ((12*a*f-100*c*o)*T0*T)//(100*L**4))


def typical():
    # Relative triple mass in the very same window as the 12 percent test
    den = sum(upper(j, 882, 176) for j in range(1, 6))
    ratio = Q(log_lower(705, 176), den)
    coeff = Q(log_lower(5844, 2078)*log_lower(705, 176)*10**6, 793*882*L**2)
    total = coeff*log_lower(2078, 2070)*log_lower(119, 118)/L**2
    assert ratio > Q(493, 1000) and coeff > Q(205, 100)
    assert total > Q(667, 10**7)
    print("typical fraction per million", int(ratio*10**6),
          "and triple mass per 10^18", int(total*T))


def integrate():
    # Every tag equals the smallest prime. Strictly disjoint rectangles.
    rows = [(i, *left(i, i+1, i+1), log_lower(i+1, i)) for i in range(1000, 1600)]
    cols = [(j, *right(j, j+1, j+1)[:2], log_lower(j+1, j)) for j in range(1000, 1400)]
    terms = Counter()
    for i, a, c, r in rows:
        for j, f, e, s in cols:
            w = max(0, a*f-c*e)*r*s*T//L**4
            terms[i+j] += w
            if min(i, j) >= 1250:
                terms[-1] += w
    ans = [sum(v for k, v in terms.items() if k >= t)
           for t in (2000, 2400, 2500, 2600, 2610)]
    assert all(x > y for x, y in zip(ans, (135*10**15, 22*10**15, 48*10**14, 23*10**12, 79*10**10)))
    assert terms[-1] > 74*10**12
    print("integrals per 10^18", ans, "both >= 1/8", terms[-1])


def six():
    v = Q(log_lower(5844, 2078)*log_lower(2078, 2070)
          *log_lower(119, 118)*log_lower(120, 119)*10**6, L**4*793*763)
    assert v > Q(462, 10**9)
    assert Q(39, 10)*585*432 < 10**6
    print("original 3 by 3 per 10^18", int(v*T))
    vals = [(2070, 2078), (2080, 2110), (1180, 1190),
            (1190, 1200), (2110, 2150), (1200, 1250)]
    assert sum(v for _, v in vals) == 9978
    mass = Q(1)
    for i, v in vals:
        mass *= Q(log_lower(v, i), L)
    assert mass > Q(29, 10**13)
    print("six-point label mass per 10^18", int(mass*T))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("assertions are required")
    marked()
    typical()
    integrate()
    six()
