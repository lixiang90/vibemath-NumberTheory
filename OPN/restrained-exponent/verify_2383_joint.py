"""Two order witnesses and a finite abundancy proof. Python 3.9+, no dependencies.

The entire input is in this file. No primality oracle, search log, or previous
sieve is used. All checks remain active under python -O.
"""
from argparse import ArgumentParser
from functools import lru_cache
from math import gcd, isqrt, prod


def require(condition, what):
    if not condition:
        raise ValueError(what)


def F(x):
    return x*x+x+1


P = 2383
Q = 481172000374611170532419
R = 489489903412178371327503815447217634649381805336011
A = 5485093
B = 17235659851290785031961604026916359033
C = 771442325737
U = 42454926752578363
V = 20333289508417
Z = 650015721992978403161823866434287669442952116344211262624465484233149

SQ = {7, 13, 19, 31, 37, 43, 61, 79, 97, 127, 139, 181, 269, 307, 313,
      331, 367, 409, 433, 499, 631, 733, 1009, 1621, 3169, 3463, 5233,
      5419, 42073, 65551, 2742547, 3348577, A, 11278213, C, 3737657091169, B}
SR = {7, 13, 19, 31, 37, 43, 61, 67, 79, 97, 127, 181, 313, 331, 751,
      811, 877, 1327, 1429, 2707, 3169, 5233, 5419, 26893, 28297, 42073,
      187963, 3348577, 3737657091169, V, U, Z}
SQR = {7, 13, 19, 31, 43, 61, 79, 97, 127, 139, 181, 307, 313, 331, 367,
       631, 733, 877, 991, 1327, 2707, 5233, 5419, 28297, 42073, 75931,
       A, C, V, U, B, Z}

# l | e_t + 1 forces the given prime divisor of Phi_l(t).
AQ = {5: 1303337891, 7: 7, 11: 23, 13: 443, 17: 12479, 19: 8779,
      23: 47, 29: 59, 37: 149, 47: 283, 53: 107, 71: 853}
AR = {5: 31, 7: 449, 13: 798331, 19: 6803, 23: 20563, 29: 59, 31: 683,
      41: 83, 43: 20899, 53: 107, 89: 179}
EXTRA = {5, 11, 109, 157, 271, 463, 2083, 3541, 1674289, 26042690887, 934415109937}
S0 = SQ | SR | SQR | EXTRA | set(AQ.values()) | set(AR.values())

# n: (base, full list of prime factors of n-1, with multiplicity)
LUCAS = {
    1202471: (7, (2, 5, 120247)),
    1674289: (26, (2, 2, 2, 2, 3, 3, 7, 11, 151)),
    2742547: (2, (2, 3, 457091)),
    3348577: (13, (2, 2, 2, 2, 2, 3, 3, 7, 11, 151)),
    5351971: (2, (2, 3, 5, 13, 13723)),
    5485093: (5, (2, 2, 3, 457091)),
    11278213: (2, (2, 2, 3, 11, 43, 1987)),
    17414021: (2, (2, 2, 5, 13, 66977)),
    19437907: (2, (2, 3, 67, 48353)),
    52314721: (22, (2, 2, 2, 2, 2, 3, 5, 73, 1493)),
    52600819: (2, (2, 3, 2237, 3919)),
    626261947: (21, (2, 3, 17, 1487, 4129)),
    1303337891: (6, (2, 5, 1103, 118163)),
    1459671841: (7, (2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 5, 11, 3413)),
    4703652431: (11, (2, 5, 41, 181, 241, 263)),
    12887295467: (2, (2, 21377, 301429)),
    26042690887: (5, (2, 3, 811, 5351971)),
    77323772803: (2, (2, 3, 12887295467)),
    91420223423: (5, (2, 11, 79, 52600819)),
    98249906483: (2, (2, 7, 13, 31, 17414021)),
    771442325737: (7, (2, 2, 2, 3, 733, 1033, 42451)),
    934415109937: (15, (2, 2, 2, 2, 3, 3, 7, 11, 43, 151, 12979)),
    3737657091169: (37, (2, 2, 2, 2, 2, 3, 3, 7, 11, 13, 19, 151, 4519)),
    20333289508417: (5, (2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 4903, 29629)),
    129060062037761: (3, (2, 2, 2, 2, 2, 2, 2, 2, 5, 7, 23, 626261947)),
    350687977050629: (2, (2, 2, 7, 137, 91420223423)),
    3394574071556671: (3, (2, 3, 3, 3, 3, 3, 5, 71867, 19437907)),
    20367444429340027: (5, (2, 3, 3394574071556671)),
    42454926752578363: (3, (2, 3, 3, 11, 47, 59, 77323772803)),
    3539188337117987414731702313: (3, (2, 2, 2, 13, 347, 398549, 52314721, 4703652431)),
    12181414548145495536685688027: (5, (2, 7, 35527, 1202471, 20367444429340027)),
    17235659851290785031961604026916359033: (5, (2, 2, 2, 3, 857, 236773, 3539188337117987414731702313)),
    650015721992978403161823866434287669442952116344211262624465484233149: (2, (2, 2, 3, 98249906483, 129060062037761, 350687977050629, 12181414548145495536685688027)),
}


@lru_cache(None)
def prime(n):
    if n <= 10**6:
        require(n > 1 and all(n % d for d in range(2, isqrt(n)+1)), ("trial", n))
        return
    base, fs = LUCAS[n]
    require(prod(fs) == n-1 and all(2 <= f < n for f in fs), ("factors", n))
    require(pow(base, n-1, n) == 1, ("Fermat", n))
    for f in set(fs):
        prime(f)
        require(gcd(pow(base, (n-1)//f, n)-1, n) == 1, ("Lucas", n, f))


def order_witness(t, level, k, lower, lift):
    d = P**level
    prime(P)
    require(1 < t == 2*k*d+1 < (d+1)**2 and t % 12 == 11, ("size", t))
    a = pow(3, d//P, t)
    require(a == lower and gcd(a-1, t) == 1 and pow(a, P, t) == 1, ("order", t))
    # Every prime divisor of t is at least d+1, hence t is prime.
    require(0 < lift < t and pow(3, d, t*t) == 1+lift*t, ("lift", t))
    require((P**14) % d == 0 and gcd(P, t) == 1, ("index", t))


def short_check():
    """A hand proof for K>=3, independent of Lucas tables and role trees."""
    for x in (7, 13, 19, 31, 43, 61, 79, 331, 5233):
        prime(x)
        if x in (7, 19, 31, 43, 79, 331):
            require(x % 4 == 3, ("role", x))
    require(len({3, Q, R, 7, 13, 19, 31, 43, 61, 79, 331, 5233}) == 12, "distinct")
    require(F(Q) % (31*79) == 0 and F(R) % (7*61) == 0, "joint start")
    require(F(31) == 3*331 and F(331) == 3*7*5233, "31 chain")
    require(F(79) == 3*7*7*43 and F(5233) == 7*31*126219, "7 and 31")
    require(F(7) == 3*19 and F(61) % 13 == 0 and 61+1 == 2*31, "61 cases")
    for terms, u, v in [({3: 6, 7: 2, 19: 2, 13: 1, 61: 1}, 17212564, 8542989),
                        ({3: 6, 7: 1, 13: 1, 31: 1, 43: 1, 61: 1, 79: 1},
                         3939696640, 1963795509)]:
        x = prod((s**(e+1)-1)//(s-1) for s, e in terms.items())
        y = prod(s**e for s, e in terms.items())
        require(x*v == y*u and u > 2*v, "short abundancy")
    print("short proof: both order witnesses, local divisibilities and abundancy OK")


def orders(short):
    order_witness(Q, 4, 7460607329, 17766998319560482103190, 280468420513100575546028)
    order_witness(R, 12, 7298359205, 179833883307588759920955167738812503956162141997025,
                  87506758645100227045491539088386519436512257130405)
    short_check()
    if short:
        return
    require(F(Q) == 31*79*A*B and F(R) == 7*61*U*V*Z, "two full factorizations")
    require({31, 79, A, B} <= SQ and {7, 61, U, V, Z} <= SR, "roots")
    require({31, 79, A, B, 7, 61, U, V, Z} <= SQR, "joint roots")
    require(all(t > 3 and t not in (Q, R) for t in S0), "separate vertices")
    for t in S0:
        prime(t)
    # R contributes nothing to Q for even e_R. In the other direction
    # ord_R(Q) = (R-1)/2, necessarily a multiple of 5.
    require(pow(R, (Q-1)//2, Q) == Q-1, "nonresidue")
    m = (R-1)//2
    require(m == 5*P**12*1459671841 and pow(Q, m, R) == 1, "cross order")
    for f in (5, P, 1459671841):
        prime(f)
        require(pow(Q, m//f, R) != 1, ("cross order factor", f))
    require(pow(5, (R-1)//5, R) != 1, "Euler prime 5")
    require(F(5) == 31 and (5**5-1)//4 == 11*71, "prime 5 exits")


def targets(number, pool):
    return frozenset(x for x in pool if number % x == 0)


def tree(pool, initial, cap):
    """Count internal nodes, excessive abundancy leaves, and surviving leaves.

    S holds normal non-Euler primes, H the exceptions and E either the Euler
    prime or None. All pending vertices must be present but have no role yet.
    """
    normal = {x: targets(F(x), pool) for x in pool}
    euler = {x: targets(x+1, pool) for x in pool if x % 4 == 1}
    require(initial and initial <= pool and cap >= 0, "bad starting set")
    nodes = cut = live = 0

    def walk(seen, S, H, E):
        nonlocal nodes, cut, live
        pending = seen - S - H - {E}
        # sigma(3^6)/3^6. For unassigned possible Euler primes use I(p).
        num, den = 1093, 729
        for x in seen:
            if x == E or (E is None and x in pending and x in euler):
                num *= x+1
                den *= x
            else:
                num *= F(x)
                den *= x*x
        if num > 2*den:
            cut += 1
            return
        if not pending:
            live += 1
            return
        nodes += 1
        x = min(pending)
        walk(seen | normal[x], S | {x}, H, E)
        if E is None and x in euler:
            walk(seen | euler[x], S, H, x)
        if len(H) < cap:
            walk(seen, S, H | {x}, E)

    walk(set(initial), set(), set(), None)
    return nodes, cut, live


def euler_bounds(blocked):
    # Here blocked consists of primes known absent when no further
    # non-Euler exception is available. Euler prime 5 is excluded in the
    # K=3 branch by the order mod R and the forbidden factor 11.
    require({7, 11, 13, 19, 31} <= blocked, "Euler starting exclusions")
    require(Q > 4766 and R > 4766 and Q % 5 and R % 5, "small exponents")
    M = Q**29 * R**9
    # If M | pi+1, h=(pi+1)/(2*M) is odd and its prime factors divide N.
    # To exclude 5 from h, use F(5)=31 and the impossibility of Euler 5.
    small = (3, 5, 7, 11, 43, 67, 4451)
    for h in range(1, 51, 2):
        if any(h % t == 0 for t in blocked | {5}):
            continue
        y = 2*h*M-1
        require(any(y > d and y % d == 0 for d in small), ("Euler prime", h))
    low = 2*51*M-1
    require(low > 10**1145, "linear bound")
    target = 10**5725
    require(17**4765 > target and low**5 > target, "large m or linear factors")
    require((2*Q**29-1)**9 > target and (2*R**9-1)**13 > target, "one linear factor")
    require(R**(9*69) > target**4 * 5**69, "degree four")
    for m in range(1, 2383, 2):
        a, b = gcd(Q-1, m), gcd(R-1, m)
        if a == b == 1:
            require(m == 1 or 2*m-1 >= 5, ("both", m))
        elif a == 1:
            require(2*m-1 >= 9, ("only Q", m))
        elif b == 1:
            require(2*m-1 >= 13, ("only R", m))
        else:
            require(b == 5 and 2*m-1 >= 69, ("nonlinear", m))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--short", action="store_true", help="only the hand proof of K >= 3")
    args = parser.parse_args()
    orders(args.short)
    if args.short:
        return
    print("orders, first lifts, factorizations and primality certificates OK")
    for pool, roots, cap in ((SQ, (Q,), 3), (SR, (R,), 3), (SQR, (Q, R), 7)):
        initial = targets(prod(F(x) for x in roots), pool)
        result = tree(pool, initial, cap)
        require(result[2] == 0, ("survivor", roots, cap, result))
        relaxed = tree(pool, initial, cap+1)
        require(relaxed[2] > 0, "control with one more exception")
        print(len(pool), len(initial), cap, result, "next-budget leaves", relaxed[2])
    blocked = {7, 11, 13, 19, 31}
    for x, data in ((Q, AQ), (R, AR)):
        for l, s in data.items():
            prime(l)
            require((x**l-1)//(x-1) % s == 0, ("cyclotomic", x, l, s))
            blocked.add(s)
    require(blocked <= S0, "all local tests present")
    for s in sorted(blocked):
        require(tree(S0, {s}, 0)[2] == 0, ("unblocked", s))
    print("zero-exception tests", len(blocked), "on", len(S0), "vertices")
    for label, data, minimum in (("Q", AQ, 31), ("R", AR, 11)):
        for k in range(3, minimum, 2):
            require(any(k % l == 0 for l in {3} | set(data)), (label, "index", k))
    require(1093 == (3**7-1)//2 and 729 == 3**6, "abundancy of 3^6")
    euler_bounds(blocked)
    print("OK: in the K=3 case e_Q >= 30, e_R >= 10, Euler component > 10^1145")
    print("If Euler exponent > 1 the component exceeds 10^5725")


if __name__ == "__main__":
    main()
