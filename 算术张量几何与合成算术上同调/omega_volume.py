"""Integer enclosures for factor-simplex masses. See omega-certification.md.

No third-party packages or numerical solver. Run with python -B.
Coordinates are multiples of 1/N. Each row has the full factor counts,
including the last bin. The two output masses are densities at 1 and 1/2.
"""

Q = 10**29
D = 36
# All units below are 1/Q. These bounds are also checked by the caller.
RESIDUAL = 10**7
ERROR = 10**17


def require(condition, detail):
    if not condition:
        raise ArithmeticError(detail)


def predecessor(v, i):
    return v[:i] + (v[i] - 1,) + v[i + 1:]


def coefficients(rhs, j, start):
    """Construct P on [j,j+1] and bound (j+z) P'(z) - rhs(z)."""
    p = [start]
    for r in range(D):
        p.append((rhs[r] - r * p[-1]) // (j * (r + 1)))
    err = j * D * (D + 1) // 2 + abs(D * p[-1] - rhs[-1])
    return p, err


def volumes(cuts, N=100, verbose=False):
    """Return (counts -> (density at 1, density at 1/2)) in units 1/Q.

    Use right-hand traces at density evaluation points. Neither evaluation
    point is an internal edge of a bin. An omitted row has exact mass zero.
    """
    cuts = tuple(cuts)
    require(N % 2 == 0 and 2 <= N <= 200, N)
    require(0 < len(cuts) <= 10 and tuple(sorted(set(cuts))) == cuts, cuts)
    a = cuts[0]
    require(a > 0 and 6 * N <= 100 * a and cuts[-1] < N and N // 2 not in cuts, cuts)
    ends = cuts[1:] + (N + 1,)
    zero = (0,) * len(cuts)
    unit = [Q] + [0] * D
    # H_empty(t) = 1 for t>=0. No coefficients are changed in place.
    last = {zero: (0, [unit] * (N - a + 1))}
    mass = {}
    worst = 0
    cells = 0
    h_error = 0
    density_error = 0
    k = 0
    while last:
        k += 1
        nxt = {}
        current = {}
        for v, (base, _) in last.items():
            for i, c in enumerate(cuts):
                if base + c < N:
                    w = v[:i] + (v[i] + 1,) + v[i + 1:]
                    current[w] = base + c
        if not current:
            break
        require(k <= 16, k)
        density_error = max(density_error, 4 * len(cuts) * h_error)
        h_error = 3 * (RESIDUAL + h_error)
        for v, base in current.items():
            terms = []
            for i, r in enumerate(v):
                if r:
                    l, row = last[predecessor(v, i)]
                    terms.append((l + cuts[i], 1, row))
                    if l + ends[i] < N:
                        terms.append((l + ends[i], -1, row))

            def value(t):
                return sum(sign * row[t - l][0] for l, sign, row in terms if t >= l)

            mass[v] = value(N), 2 * value(N // 2)
            if base + a >= N:
                continue
            polynomials = []
            x = 0
            for j in range(base, N - a):
                rhs = [0] * (D + 1)
                for l, sign, row in terms:
                    if j >= l:
                        b = row[j - l]
                        if sign == 1:
                            rhs = [u + w for u, w in zip(rhs, b)]
                        else:
                            rhs = [u - w for u, w in zip(rhs, b)]
                p, res = coefficients(rhs, j, x)
                worst = max(worst, res)
                polynomials.append(p)
                cells += 1
                x = sum(p)
            polynomials.append([x])
            nxt[v] = (base, polynomials)
        last = nxt
    require(worst <= RESIDUAL, ("ODE residual", worst))
    require(density_error <= ERROR, ("density", density_error))
    if verbose:
        print("N, bins, rows, cells, max residual, density error in 1/Q units")
        print(N, cuts, len(mass), cells, worst, density_error)
    return mass


def interval(x):
    return max(0, x - ERROR), max(0, x + ERROR)


def total(mass, predicate=lambda v: True, scale=0):
    lo = hi = 0
    for v, row in mass.items():
        if predicate(v):
            x, y = interval(row[scale])
            lo += x
            hi += y
    return lo, hi


def decimal(x, places=10, unit=Q, up=False):
    v = -((-x * 10**places) // unit) if up else (x * 10**places) // unit
    return ("-" if v < 0 else "") + f"{abs(v)//10**places}.{abs(v)%10**places:0{places}d}"


if __name__ == "__main__":
    for n in (4, 5, 6, 7, 8, 9, 10):
        table = volumes((10,), N=10*n)
        print(n, "U, odd, even, upper-sieve density")
        items = [total(table)[0],
                 total(table, lambda v: sum(v) % 2 == 1)[0],
                 total(table, lambda v: sum(v) % 2 == 0)[0],
                 2 * total(table, lambda v: sum(v) % 2 == 1, 1)[1]]
        print(" ".join(decimal(t, up=(i == 3)) for i, t in enumerate(items)))
