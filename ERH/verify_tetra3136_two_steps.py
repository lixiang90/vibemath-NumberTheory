"""Exact marked-section calculations in the 3136 example (SymPy 1.14)."""

from itertools import combinations, combinations_with_replacement
from math import factorial, prod

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form


X = sp.symbols("x1:4")
C = sp.symbols("c1:4")
A, B = sp.symbols("a b", nonzero=True)
PRECISION = 18


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def pullback(poly, factor):
    return poly.xreplace({X[1]: factor * X[1], X[2]: factor * X[2]})


def coefficients(columns, degree):
    rows = [sp.prod(indices) for indices in combinations_with_replacement(X, degree)]
    polys = [sp.Poly(f, *X) for f in columns]
    return rows, sp.Matrix([[f.coeff_monomial(m) for f in polys] for m in rows])


def raw_hessian():
    x, y, z = X
    h = -x * y * z * (x + y + z)
    pairs = list(combinations_with_replacement(X, 2))
    _, ordinary = coefficients([h.diff(i, j) for i, j in pairs], 2)
    divided = ordinary * sp.diag(*(sp.Rational(1, 2) if i == j else 1 for i, j in pairs))
    require(ordinary.det() == -8 and divided.det() == -1, "Hessian determinants")
    smith = smith_normal_form(ordinary, domain=sp.ZZ)
    require([abs(a) for a in smith.diagonal()] == [1, 1, 1, 2, 2, 2], "Hessian Smith form")


def marked_matrices():
    x, y, z = X
    c, d, e = C
    terms = [unit * var**2 for unit, var in zip(C, X)]
    h = 2 * sum(t**2 for t in terms) - sum(terms)**2
    split_form = (x+y+z) * (x-y-z) * (-x+y-z) * (-x-y+z)
    require(sp.expand(split_form - h.subs(dict.fromkeys(C, 1))) == 0, "Character coordinates")
    first = [pullback(h, A).diff(var) for var in X]
    scaled_units = (c, A**2*d, A**2*e)
    trace = sum(unit * var**2 for unit, var in zip(scaled_units, X))
    for col, unit, var in zip(first, scaled_units, X):
        require(sp.expand(col - 4*unit*var*(2*unit*var**2 - trace)) == 0, "First marked derivative")
    second = [pullback(col, B).diff(y) for col in first]
    rows1, mat1 = coefficients(first, 3)
    rows2, mat2 = coefficients(second, 2)
    for rows, mat, factors, selected, units in [
        (rows1, mat1, [4, 4*A**2, 4*A**2], [x**3, x**2*y, x**2*z], [c**2, -c*d, -c*e]),
        (rows2, mat2, [8*A**2*B**2, 4*A**2*B, 8*A**4*B**3],
         [x*y, x**2, y*z], [-c*d, -c*d, -d*e]),
    ]:
        primitive = mat * sp.diag(*(1 / sp.sympify(f) for f in factors))
        for entry in primitive:
            sp.Poly(sp.cancel(entry), A, B, *C, domain=sp.ZZ)
        minor = primitive.extract([rows.index(m) for m in selected], range(3))
        require(minor.applyfunc(sp.cancel) == sp.diag(*units), "Fixed primitive minor")

    for j, var in enumerate(X):
        a_j = 1 if j == 0 else A
        rhs = a_j * A * B * pullback(h.diff(var, y), A*B)
        require(sp.expand(second[j] - rhs) == 0, "Two marked chain rules")

    # Unit character parameters and positive real |a|, |b| suffice here:
    # every coefficient is a single scalar monomial, with disjoint column supports.
    orthogonal = mat2.subs(dict.fromkeys(C, 1)) / 4
    weights = [prod(factorial(m.as_powers_dict().get(v, 0)) for v in X) for m in rows2]
    gram = orthogonal.T * sp.diag(*weights) * orthogonal
    r = (A*B)**4
    expected = sp.diag(4*r, (20*r**2 + 2*r)/B**2, 4*r**2/B**2)
    require((gram - expected).applyfunc(sp.expand) == sp.zeros(3), "Quadratic Fock Gram matrix")

    # At the connected prime above 13, the two moving parameters are raised to
    # 13^2. In the split chart the direction multipliers are lambda_i*lambda_2.
    frobenius_degree = 13**2
    witness_rows = [x*y**frobenius_degree, x**2, y**frobenius_degree*z**frobenius_degree]
    base = h.subs(dict.fromkeys(C, 1))
    series = [base.diff(var, y).xreplace({y: y**frobenius_degree, z: z**frobenius_degree})
              for var in X]
    units = sp.Matrix([[sp.Poly(f, *X).coeff_monomial(m) for f in series] for m in witness_rows])
    require(units == sp.diag(-8, -4, -8), "High formal coefficients after inseparable pullback")
    require(int(units.det())**2 * 5**3 % 13 == 11, "Unit determinant over the residue splitting field")
    return mat1, mat2


def hensel(p, residue, polynomial, derivative):
    root = residue
    modulus = p
    require(polynomial(root) % p == 0 and derivative(root) % p != 0, "Simple residue root")
    for _ in range(1, PRECISION):
        digit = -(polynomial(root) // modulus) * pow(derivative(root), -1, p) % p
        root += digit * modulus
        modulus *= p
    require(polynomial(root) % modulus == 0, "Hensel lift")
    return root


def valuation(n, p):
    n = int(n) % (p**PRECISION)
    if n == 0:
        return PRECISION
    order = 0
    while n % p == 0:
        order += 1
        n //= p
    return order


def local_smith(matrix, p):
    previous = 0
    orders = []
    for k in range(1, matrix.cols + 1):
        order = min(valuation(matrix.extract(rows, cols).det(), p)
                    for rows in combinations(range(matrix.rows), k)
                    for cols in combinations(range(matrix.cols), k))
        require(order < PRECISION, "Increase the p-adic precision")
        orders.append(order - previous)
        previous = order
    return tuple(orders)


def check_place(p, r0, i0, first_matrix, second_matrix, gaussian=(3, 2)):
    modulus = p**PRECISION
    r = hensel(p, r0, lambda t: t**3 - t*t - 2*t + 1, lambda t: 3*t*t - 2*t - 2)
    roots = [r]
    for _ in range(2):
        roots.append((2 - roots[-1]**2) % modulus)
    units = [(2*t - 1) % modulus for t in roots]
    require(sp.prod(units) % modulus == 1, "Cubic unit norm")
    signs = [pow(t, (p-1)//2, p) for t in units]
    require(signs == ([1, p-1, p-1] if p == 13 else [1, 1, 1]), "Relative Frobenius")
    i = hensel(p, i0, lambda t: t*t + 1, lambda t: 2*t)
    real, imag = gaussian
    alpha, conjugate = (real + imag*i) % modulus, (real - imag*i) % modulus
    norm = real**2 + imag**2
    require(alpha * conjugate % modulus == norm, "Gaussian prime norm")
    a = valuation(alpha, p)
    if gaussian == (9, -10):
        require(norm == p == 181 and signs == [1, 1, 1] and a == 1, "Split-prime control")

    def evaluate(matrix, b):
        data = {A: alpha, B: b, **dict(zip(C, units))}
        return matrix.subs(data).applyfunc(lambda n: int(n) % modulus)

    jets = local_smith(evaluate(first_matrix, 1), p)
    require(jets == (0, 2*a, 2*a), "One-step jet index")
    print(f"p={p}, i={i0}, multiplier={real}{imag:+d}i: first whole {(0,a,a)}, jets {jets}")
    for name, b in [("identity", 1), ("same", alpha), ("adjoint", conjugate)]:
        v = valuation(b, p)
        jets = local_smith(evaluate(second_matrix, b), p)
        expected = sorted([2*(a+v), 2*a+v, 4*a+3*v])
        require(jets == tuple(expected), "Two-step jet index")
        whole = (a+v, 2*a+v, 2*a+v)
        print(f"  {name:8s} whole {whole}, jets {jets}, determinant orders {sum(whole)}/{sum(jets)}")


if __name__ == "__main__":
    raw_hessian()
    matrices = marked_matrices()
    for place in [(13, 5, 5), (13, 5, 8), (181, 81, 19), (181, 81, 162)]:
        check_place(*place, *matrices)
    check_place(181, 81, 19, *matrices, gaussian=(9, -10))
