"""Checks of the circle bounds and finite factor identities, Python 3.10+."""
from array import array
from fractions import Fraction as Q
from math import factorial
from itertools import combinations
from refine_bounds import bounds, ceiling, S, N


def moments():
    _, _, low, high, _ = bounds()
    assert high[3] < 2 and high[4] < 1
    prev = array('q', [0])*N + array('q', [S])*(9*N+1)
    for k in range(2, 5):
        upper = array('q', [0])*(10*N+1)
        for i in range(k*N+1, 10*N+1):
            upper[i] = upper[i-1] + ceiling(
                k*prev[i-N]*(i-1)**k, N*(i-1-N)**k)
        prev = upper
        variance = (Q(upper[-1], S) /
                    (factorial(k)**2 * factorial(k-1) * low[k]**2) - 1)
        print('k, b lower in millionths, J upper in thousandths',
              k, int(low[k]*10**6), ceiling(upper[-1]*1000, S))
        if k in (3, 4):
            assert variance < V[k]**2


V = {3: Q(1123, 1000), 4: Q(2004, 1000)}


def single(k, eta, n):
    return 18*eta*k*(k-1)+k*V[k]*(36*eta*(n-k)+Q(3, n))


def mixed(k, j, eta, n):
    s = sum(Q(1, i) for start in (k, j) for i in range(start, n))
    return (36*eta*(k*(k-1)+j*(j-1))
            +k*j*V[k]*V[j]*(36*eta*s+Q(3, n*n)))


def certificates():
    for d, n, limit in ((20000, 41, 335), (25000, 46, 277), (50000, 65, 152),
                         (100000, 92, 83), (1000000, 289, 11)):
        eta = Q(1, d)
        assert 12*(n-1)**2 < d <= 12*n*n
        a, b = (single(k, eta, n) for k in (3, 4))
        e = mixed(3, 4, eta, n)
        assert e < Q(limit, 1000)
        if d == 50000:
            assert a < Q(309, 1000)
        if d == 1000000:
            assert b < Q(166, 1000) and a+b < Q(236, 1000)
        print('1/eta, N, E3 E4 mixed upper in millionths', d, n,
              *(ceiling(t.numerator*10**6, t.denominator) for t in (a, b, e)))


def partitions(n, least=1):
    yield (n,)
    for x in range(least, n//2+1):
        for rest in partitions(n-x, x):
            yield (x,)+rest


def product_model():
    # w, A and partial derivative of w in the activity parameter.
    c, lam = Q(1, 20), Q(1, 4)

    def delay(t):
        if t < 0:
            return Q(0)
        return 1+sum((-lam)**r*(t-r*c)**r/factorial(r)
                     for r in range(1, t//c+1))

    def weight(t):
        v = 1+sum((-lam)**r*t*(t-r*c)**(r-1)/factorial(r)
                  for r in range(1, t//c+1))
        dw = -sum((-lam)**(r-1)*t*(t-r*c)**(r-1)/factorial(r-1)
                  for r in range(1, t//c+1))
        assert v == delay(t)-lam*c*delay(t-c)
        assert dw == -t*delay(t-c)
        return v

    values = [weight(Q(i, 40)) for i in range(41)]
    for i in range(1, 41):
        for j in range(i+1, 41):
            assert values[i]**j > values[j]**i
    prime = values[-1]
    g3 = Q(27, 6*20**2*2)*(weight(Q(2, 5))**5-prime**2)/2
    g4 = Q(256, 24*50**3)*(weight(Q(3, 10))**10-prime**3)/3
    assert g3 > 0 and g4 > 0
    assert c*g3**2 > Q(3, 10**49)
    assert c*g3*g4 > Q(1, 10**45)
    print('product model: q33 > 3e-49, 2-q34 > 1e-45')


def finite():
    count = 0
    for n in range(1, 27):
        for x in partitions(n):
            k = len(x)
            dense = all(x[i] <= 2*sum(x[:i]) for i in range(1, k))
            y = list(x)
            while len(y) > 1 and y[1] <= 2*y[0]:
                y = sorted([y[0]+y[1]]+y[2:])
            assert dense == (len(y) == 1)
            if k <= 9:
                value = sum((-1)**r*(n-sum(a))**2 for r in range(k+1)
                            for a in combinations(x, r))
                assert value == (n*n if k == 1 else 2*x[0]*x[1] if k == 2 else 0)
            count += 1
    print('integer partitions checked', count)
    for k, j in ((3, 3), (3, 4), (4, 3), (4, 4)):
        for p in (Q(0), Q(1, 3), Q(1), Q(2)):
            def cell(r, s):
                return 1+(-1)**(r+s)*(p-1)
            a, b = (-1)**(k+1), (-1)**(j+1)
            delta = a*b*(cell(k,j)-1)-a*(cell(k,1)-1)-b*(cell(1,j)-1)+p-1
            assert delta == 0
            if (k, j) == (3, 4):
                assert delta == -cell(3,4)-cell(3,1)+cell(1,4)+p


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('assertions required')
    moments()
    certificates()
    product_model()
    finite()
