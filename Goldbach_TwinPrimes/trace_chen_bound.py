"""Exact lower certificate for the restricted Chen count in trace-rough.md.

No third-party packages. Run with Python 3. All rounding in the proof uses
integer or rational arithmetic. Decimal strings are for reporting only.
"""
from fractions import Fraction as Q

SCALE = 10**14


def down(x):
    return x.numerator * SCALE // x.denominator


def up(x):
    return -down(-x)


def log_interval(x, terms=12):
    """Outward bounds for log(x) when 1 <= x <= 2."""
    assert 1 <= x <= 2
    if x == 1:
        return Q(0), Q(0)
    t = (x - 1) / (x + 1)
    a, b = t.numerator, t.denominator
    # 2 * sum t^(2*j+1)/(2*j+1). Round downward in each summand.
    u, v = a, b
    s = 0
    for j in range(terms):
        s += (2 * SCALE * u) // ((2*j+1) * v)
        u *= a*a
        v *= b*b
    tail = Q(2*u*b*b, (2*terms+1)*v*(b*b-a*a))
    return Q(s, SCALE), Q(s + terms + up(tail), SCALE)


def certificate(n=4096, beta=Q(23, 25)):
    # Both logarithms used in the rectangle estimates have arguments in [1,2].
    s_i = 0
    s_j = 0
    hi = (Q(1, 3) - Q(1, 10)) / n
    for j in range(n):
        t = Q(1, 10) + hi*j
        s_i += up(log_interval(2-3*t)[1] / (t*(1-t)))
        left, right = 3 + Q(j, n), 3 + Q(j+1, n)
        f = log_interval(right-2)[1] / (right-1)
        h = log_interval(left*(5-left)/4)[1]
        s_j += up(2*f*h)
    i_max = hi*s_i/SCALE
    j_max = Q(s_j, n*SCALE)
    main_min = 2*log_interval(Q(2))[0]
    loss_max = 4*log_interval(1/beta)[1]
    lower = main_min - j_max - 2*i_max - loss_max
    return (main_min, j_max, i_max, loss_max, lower)


def format_bound(name, x, lower=False):
    v = down(x) if lower else up(x)
    print(f"{name} {'>=' if lower else '<='} {v}/{SCALE}")


if __name__ == "__main__":
    a, j, i, d, v = certificate()
    format_bound("2log2", a, True)
    format_bound("J", j)
    format_bound("I", i)
    format_bound("4log(25/23)", d)
    format_bound("net", v, True)
    assert v > Q(1, 100)
