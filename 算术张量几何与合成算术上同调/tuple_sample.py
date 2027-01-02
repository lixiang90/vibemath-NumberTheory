"""Integer diagnostics for the weighted laws. All constants in the table are finite."""
from array import array
from math import expm1, fsum, log, log1p, prod, exp, isclose

MAX_X = 200000
P_LIMIT = 500000
isprime = bytearray(b'\1')*(P_LIMIT+1)
isprime[:2] = b'\0\0'
for p in range(2, int(P_LIMIT**0.5)+1):
    if isprime[p]:
        isprime[p*p::p] = b'\0' * len(range(p*p, P_LIMIT+1, p))
primes = [p for p in range(P_LIMIT+1) if isprime[p]]
cases = [((0, 2), 1/5), ((0, 2, 6), 3/25), ((0, 2, 6, 8), 2/25)]


def singular(H):
    return exp(fsum(log1p(-len({h % p for h in H})/p)
                    - len(H)*log1p(-1/p) for p in primes))


def mu(n):
    ans = 1
    for p in primes:
        if p > n:
            break
        if n % p == 0:
            n //= p
            ans *= -1
            if n % p == 0:
                return 0
    return ans


def one_scale(x):
    L = log(3*x)
    size = x+10
    start = x+1
    sign = array("b", [-1])*size
    radlog = array("d", [0])*size
    neg = array("d", [-L/4])*size
    q = (1, 4, 8)
    A = {m: array("d", [L/m])*size for m in q}
    for p in primes:
        if p >= start+size:
            break
        u = log(p)
        a, b, c = (-expm1(-m*u/L) for m in q)
        for j in range((-start) % p, size, p):
            sign[j] *= -1
            radlog[j] += u
            neg[j] *= -expm1(4*u/L)
            A[1][j] *= a
            A[4][j] *= b
            A[8][j] *= c
    for j in range(size):
        assert isclose(neg[j], sign[j]*exp(4*radlog[j]/L)*A[4][j], rel_tol=1e-12)
    for H, alpha in cases:
        k = len(H)
        S = series[H]
        W = array("d", [0])*size
        for d in range(1, int(exp(alpha*L))+1):
            val = mu(d)*(1-log(d)/(alpha*L))
            if val:
                for j in range((-start) % d, size, d):
                    W[j] += val
        for j, v in enumerate(W):
            W[j] = L*v*v
        total = score = marked = all_weight = 0.0
        number = 0
        marginal = [0.0]*k
        G = [0., 0., 0.]
        C = [0., 0.]
        soft = array("d", [0])*size
        for j in range(size):
            v = log(start+j)
            soft[j] = A[4][j]*(4*v/L)/(-expm1(-4*v/L))
            if isprime[start+j]:
                assert isclose(soft[j], v, rel_tol=1e-12)
        error = 0.0
        for n in range(x):
            I = [n+h for h in H]
            r = [j for j in I if isprime[start+j]]
            z = k-len(r)
            wt = prod(W[j] for j in I)
            total += wt
            if z == 0:
                number += 1
                all_weight += wt
            for i, j in enumerate(I):
                if isprime[start+j]:
                    marginal[i] += wt
            score += max(z-1, 0)*wt
            g1 = prod(A[1][j] for j in I)
            G[0] += g1
            G[1] += prod(A[4][j] for j in I)
            G[2] += prod(A[8][j] for j in I)
            for idx, m in enumerate((4, 8)):
                C[idx] += g1*fsum(sign[j]*A[m][j]/A[1][j] for j in I)/k
            # Identity for the continuous positive weight at m=4.
            b = prod(soft[j] for j in I)
            a = prod(log(start+j) for j in I) if z == 0 else 0
            single = fsum(log(start+j)*b/soft[j] for j in r)
            rhs = (k-1)*b-single+a
            error = max(error, abs(max(z-1, 0)*b-rhs)/max(1, b))
            marked += max(z-1, 0)*b
        assert error < 1e-11
        p = [v/total for v in marginal]
        target = all_weight/total
        assert abs(target-number*L**k/total) < 1e-10
        assert abs(target-(score/total-(k-1)+sum(p))) < 1e-10
        ratio = target/prod(p)
        fmt = lambda v: "%.7f" % v
        print("law", x, k, number, *(fmt(v) for v in p),
              "joint", fmt(target), "ratio", fmt(ratio),
              "score", fmt(score/total), "HL", fmt(number*L**k/(x*S)))
        print("soft", x, k, *(fmt(v/(x*S)) for v in G+C+[marked]))


if __name__ == "__main__":
    assert __debug__, "Enable assertions."
    series = {H: singular(H) for H, _ in cases}
    for H, a in cases:
        print("H", H, "alpha", a, "singular product cutoff", P_LIMIT, "%.8f" % series[H])
    print("law x k count marginals joint ratio score HL")
    print("soft x k G(1) G(4) G(8) C(4;1,...) C(8;1,...) Q(4)")
    for x in (10000, 50000, MAX_X):
        one_scale(x)
