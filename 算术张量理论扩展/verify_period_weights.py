"""Exact finite tests of gaps, boundary intervals, and sector exponents."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import factorial


def bracket(a, b):
    d = Counter()
    for x, i in a.items():
        for y, j in b.items():
            d[x+y] += i*j
            d[y+x] -= i*j
    return {w: t for w, t in d.items() if t}


def rank(rows):
    pivot = {}
    for row in rows:
        r = {w: Q(t) for w, t in row.items() if t}
        while r:
            w = max(r)
            if w not in pivot:
                pivot[w] = {a: b/r[w] for a, b in r.items()}
                break
            x = r[w]
            for a, b in pivot[w].items():
                r[a] = r.get(a, 0)-x*b
                if not r[a]:
                    del r[a]
    return len(pivot)


def gaps():
    a, b, c, e = ({x:1} for x in "abce")
    rows = [e, bracket(a, c), bracket(b, c), bracket(a, bracket(a, b)),
            bracket(b, bracket(a, b))]
    def permitted(w, shape):
        weights = [0]
        for letter in reversed(w):
            weights.append(weights[-1] - 2*dict(a=1, b=1, c=2, e=3)[letter])
        return any(set(shift+x for x in weights) <= shape for shift in shape)
    dims = []
    for mid in [set(), {-2}, {-4}, {-2,-4}]:
        shape = mid | {0, -6}
        dims.append(rank([{w:t for w,t in row.items() if permitted(w,shape)}
                          for row in rows]))
    assert dims == [1,3,3,5]
    print("allowed word ranks", dims)


def strata():
    cases = lifts = 0
    for d in range(16):
        for j in range(2*d+1):
            ell = min(j, 2*d-j)
            for c0, c1 in product(range(d+1), repeat=2):
                weights = {j-s+t for s in range(c0+1) for t in range(c1+1)
                           if 0 <= j-s-t <= 2*(d-s-t)}
                a, b = min(ell,c0), min(ell,c1)
                assert weights == set(range(j-a, j+b+1))
                cases += 1
                a, b = sorted((a,b))
                r = (a+b)//2
                for n in range(1, ell+2):
                    choices = [m for m in range(n+1) if m <= a and 2*n-m <= b]
                    assert bool(choices) == (n <= r)
                    if choices:
                        assert min(a,n) in choices and 2*n-min(a,n) <= ell
                        lifts += 1
    print("boundary intervals",cases,"positive lifts",lifts)


def cube():
    # Every nonempty proper subset occurs as a terminal set in an ordering.
    # Count ALL admissible prefix and suffix factors supported on that set.
    subsets = 0
    for n in range(1,15):
        for mask in range(1, (1 << (n+1))-1):
            count = sum(mask & ((1<<i)-1) == ((1<<i)-1) for i in range(2,n+1))
            count += sum(mask >> i == (1 << (n+1-i))-1 for i in range(1,n))
            assert count <= mask.bit_count()-1
            subsets += 1
    tests = 0
    for n in range(1,6):
        x = [Q(j+1,j+3) for j in range(n)]
        m = [Q(1)]
        for t in x:
            m.append(m[-1]*t)
        h = sum(m)
        jac = Q(1,h**(n+1))
        for j,t in enumerate(x,1):
            jac *= t**(n-j)
        for order in permutations(range(n+1)):
            u = [order.index(i) for i in range(n+1)]
            # Differentiate t_i = (sum_j<i m_{u_j})/H exactly
            mat = []
            for i in range(1,n+1):
                s = sum(m[a] for a in u[:i])
                mat.append([(sum(m[a] for a in u[:i] if a >= j)*h
                             -s*sum(m[j:]))/(h*h*x[j-1]) for j in range(1,n+1)])
            det = Q(1)
            for i in range(n):
                p = next(k for k in range(i,n) if mat[k][i])
                if p != i:
                    det = -det
                    mat[i],mat[p] = mat[p],mat[i]
                det *= mat[i][i]
                for k in range(i+1,n):
                    z = mat[k][i]/mat[i][i]
                    for j in range(i,n):
                        mat[k][j] -= z*mat[i][j]
            assert abs(det) == jac
            tests += 1
    assert tests == sum(factorial(i+1) for i in range(1,6))
    print("sector terminal subsets", subsets, "Jacobian determinants", tests)


if __name__ == "__main__":
    gaps()
    strata()
    cube()
