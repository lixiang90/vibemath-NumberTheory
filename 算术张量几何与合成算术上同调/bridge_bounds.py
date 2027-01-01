"""Integer and rational upper bounds for the two comparison errors. Python 3."""
from fractions import Fraction as F
from math import factorial

N, S, END = 10000, 10**20, 20
GAMMA_BOUND = F(562, 1000)
LIMITS = {
    5: ("0.353", "0.148"),
    6: ("0.039", "0.017"),
    7: ("0.0031", "0.0015"),
    8: ("0.00019", "0.000091"),
    10: ("0.00000038", "0.00000020"),
}


def ceil_div(x, y):
    return (x + y - 1) // y


def grids():
    # rho(t) = integral_{t-1}^t rho(v) dv / t. Use left endpoints.
    a = [S] * (N + 1)
    window = N * S
    for i in range(N + 1, END * N + 1):
        upper = ceil_div(window, i)
        a.append(upper)
        window += upper - a[i - N]

    # B'(s) = B(s-1)/(s-1) for s>2. Right numerator, left denominator.
    b = [0] * N + [S] * (N + 1)
    for i in range(2 * N + 1, END * N + 1):
        b.append(b[-1] + ceil_div(b[i - N], i - 1 - N))
    return a, b


def bounds(r, a, b):
    assert 4 <= r <= END // 2
    rho = F(a[(r - 1) * N], S)
    tail = F(sum(a[(r - 2) * N:-1]), S * N) + F(END + 1, END * factorial(END))
    e = 2 * GAMMA_BOUND * r / (r - 1) * tail
    m = GAMMA_BOUND * F(sum(b[N + 1:r * N + 1]), S * N)
    c = F(b[2 * r * N], S) - 1
    return e, m, 4 * (1 + m) * rho + (m + c) * e, (1 + m) * e


def out(q):
    # All displayed numbers are also rounded up.
    s = ceil_div(q.numerator * 10**12, q.denominator)
    return f"{s // 10**12}.{s % 10**12:012d}"


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required")
    h = sum(F(1, j) for j in range(1, 1001))
    # gamma >= H_1000 - log(1001); Taylor terms are positive.
    assert GAMMA_BOUND * sum(h**j / factorial(j) for j in range(31)) > 1001
    a, b = grids()
    print("R E_upper M_upper A_upper G_upper")
    for r, (cap_p, cap_q) in LIMITS.items():
        values = bounds(r, a, b)
        assert values[2] < F(cap_p) and values[3] < F(cap_q)
        print(r, *(out(q) for q in values))


if __name__ == "__main__":
    main()
