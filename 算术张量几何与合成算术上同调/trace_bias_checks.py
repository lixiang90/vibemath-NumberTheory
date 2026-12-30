"""Check the local biased correction of LI, with exact rational arithmetic.

Python 3.9+, standard library. These finite cases check the construction,
including a tiny lower-order term that can mask the saving for small p.
"""
from fractions import Fraction as F


def solve(rows):
    # Integer elimination with exact divisions. The principal minor is positive.
    n = len(rows)
    previous = 1
    for i in range(n):
        pivot = rows[i][i]
        assert pivot > 0
        for j in range(i+1, n):
            a = rows[j][i]
            for k in range(i+1, n+1):
                num = pivot*rows[j][k] - a*rows[i][k]
                rows[j][k], remainder = divmod(num, previous)
                assert remainder == 0
            rows[j][i] = 0
        previous = pivot
    x = [F(0)]*n
    for i in reversed(range(n)):
        x[i] = (F(rows[i][n]) - sum(rows[i][j]*x[j]
                                    for j in range(i+1, n))) / rows[i][i]
    return x


def check(p, h):
    n = p-1
    # Fix the last potential in each of the last two parts to zero.
    # Adding constants to the three parts which sum to zero does not
    # affect M^t f. The independent equations form a positive minor.
    omitted = {2*n-1, 3*n-1}
    idx = {v: i for i, v in enumerate(v for v in range(3*n) if v not in omitted)}
    width = len(idx)
    mat = [[0]*(width+1) for _ in range(width)]
    den = 900*n**3
    for row in mat:
        row[-1] = den
    edges = []
    for x in range(1, p):
        for z in range(1, p):
            y, w = (x+1+z) % p, (h-x+z) % p
            if not y or not w:
                continue
            edge = (x-1, n+y-1, 2*n+w-1)
            # a_e = (p/n)^2 * (899/(900*n) + 1_{z=-1}/900)
            a = p*p*(899+n*(z == n))
            edges.append((edge, a))
            for v in edge:
                if v not in idx:
                    continue
                row = mat[idx[v]]
                row[-1] -= a
                for u in edge:
                    if u in idx:
                        row[idx[u]] += 1
    vals = solve(mat)
    f = [vals[idx[v]] if v in idx else F(0) for v in range(3*n)]
    loads = [F(0)]*(3*n)
    total = q = cost = 0
    for edge, a in edges:
        correction = sum(f[v] for v in edge)
        omega = (a+correction)/a
        assert omega > 0
        for v in edge:
            loads[v] += a*omega
        total += a
        q += a*omega**2
        cost += correction**2/a
    assert loads == [den]*(3*n)
    assert q == 2*n*den-total+cost
    return q/(n*den)


def bound_check():
    # An elementary finite instantiation of the large-p inequalities for k=3.
    # Use the worst allowed number of lost labels at each vertex.
    for n in (1000000, 10000000, 100000000):
        tau = F(1, 900)
        g = F(n+1, n)**2
        mean_lb = g * (1 - (2-tau)/n)
        # max |d_v - 1 + tau*is_missing| <= 4/n, <=3 missing vertices.
        assert max(g-1, 1-g*F(n-2, n)) <= F(4, n)
        norm2 = 6*tau*tau + F(96, n)
        assert 24*(tau+F(4, n)) <= F(1, 2)
        assert 2-mean_lb+4*norm2/n <= 1-tau/(2*n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    bound_check()
    print("large-n bound instances:", 3)
    for prime in (17, 19, 23):
        values = [check(prime, h) for h in range(prime)]
        print("p =", prime, "cases =", len(values),
              "Q < 1 in", sum(v < 1 for v in values))
