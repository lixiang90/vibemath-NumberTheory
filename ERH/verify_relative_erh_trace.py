"""Exact group and lattice checks for the relative splitting-prime criterion."""

from itertools import combinations, permutations
from math import comb, gcd


def compose(g, h):
    return tuple(g[i] for i in h)


def inverse(g):
    return tuple(g.index(i) for i in range(len(g)))


def subgroup(generators, identity):
    elements = {identity}
    pending = [identity]
    while pending:
        g = pending.pop()
        for h in generators:
            product = compose(g, h)
            if product not in elements:
                elements.add(product)
                pending.append(product)
    return elements


def even(g):
    return sum(a > b for a, b in combinations(g, 2)) % 2 == 0


def determinant(rows):
    if not rows:
        return 1
    return sum((-1)**j * x * determinant([r[:j] + r[j+1:] for r in rows[1:]])
               for j, x in enumerate(rows[0]))


def smith_diagonal(matrix):
    """Gcds of minors, for the two- and three-dimensional integral lattices."""
    size = len(matrix)
    previous = 1
    diagonal = []
    for length in range(1, size + 1):
        minors_gcd = 0
        masks = list(combinations(range(size), length))
        for rows in masks:
            for cols in masks:
                minor = [[matrix[i][j] for j in cols] for i in rows]
                minors_gcd = gcd(minors_gcd, determinant(minor))
        if not minors_gcd:
            return diagonal + [0] * (size - len(diagonal))
        diagonal.append(minors_gcd // previous)
        previous = minors_gcd
    return diagonal


def check_marked_coefficients(size):
    """Extract a signed identity minor from the derivatives of -prod(x)*sum(x)."""
    columns = []
    for direction in range(size):
        derivative = {}
        for doubled in range(size):
            powers = [1] * size
            powers[doubled] += 1
            coefficient = -powers[direction]
            powers[direction] -= 1
            key = tuple(powers)
            derivative[key] = derivative.get(key, 0) + coefficient
        columns.append(derivative)
    for b in range(size):
        powers = [1] * size
        powers[b] = 0
        powers[(b + 1) % size] = 2
        row = [column.get(tuple(powers), 0) for column in columns]
        if row != [-int(j == b) for j in range(size)]:
            raise ArithmeticError("The marked derivatives must have an integral left inverse")


def check_lattice(kernel, identity, expected_smith):
    labels = sorted(kernel)
    size = len(labels) - 1
    check_marked_coefficients(size)
    gram = [[1 + int(i == j) for j in range(size)] for i in range(size)]
    if smith_diagonal(gram) != [1] * (size - 1) + [size + 1]:
        raise ArithmeticError("Polarization on the trace kernel")
    for g in labels:
        # The basis e_j - e_last has its first size coordinates equal to e_j.
        perm = [labels.index(compose(g, h)) for h in labels]
        difference = [[int(i == j) - int(i == perm[j]) + int(i == perm[-1])
                       for j in range(size)] for i in range(size)]
        target = [0] * size if g == identity else expected_smith
        if smith_diagonal(difference) != target:
            raise ArithmeticError("Frobenius on the augmentation lattice")


def check_group(name, conjugation, alternating, expected, expected_smith=None):
    identity = tuple(range(len(conjugation)))
    group = {g for g in permutations(identity) if not alternating or even(g)}
    conjugates = {compose(compose(g, conjugation), inverse(g)) for g in group}
    real_kernel = subgroup(conjugates, identity)
    cm_kernel = subgroup({compose(c, conjugation) for c in conjugates}, identity)
    commutators = {compose(compose(g, h), inverse(compose(h, g)))
                   for g in real_kernel for h in real_kernel}
    derived = subgroup(commutators, identity)
    lost = cm_kernel - {identity}
    square_count = sum(compose(g, g) in lost for g in group)
    counts = (len(group), len(real_kernel), len(cm_kernel), len(derived), square_count)
    if counts != expected:
        raise ArithmeticError((name, counts, expected))
    if expected_smith is not None:
        check_lattice(cm_kernel, identity, expected_smith)
    print(f"{name}: |G|, |R|, |D|, |[R,R]|, square count = {counts}")
    if expected_smith is not None:
        print(f"  nonidentity Smith diagonal {expected_smith}; signed jet minor verified")


def roots_mod(coefficients, p):
    def value(x):
        y = 0
        for coefficient in coefficients:
            y = (y * x + coefficient) % p
        return y
    return [x for x in range(p) if value(x) == 0]


def trace_kernel_count(p, residue_degree, degree):
    """Count the Weil restriction over F_p, then quotient by A(F_p)."""
    squares = {y * y % p for y in range(p)}
    count = 1
    for x in range(p):
        rhs = (x**3 - x) % p
        if rhs == 0:
            count += 1
        elif rhs in squares:
            count += 2
    trace = p + 1 - count
    previous, current = 2, trace
    for _ in range(2, residue_degree + 1):
        previous, current = current, trace * current - p * previous
    extended_count = p**residue_degree + 1 - current
    kernel, remainder = divmod(extended_count**(degree // residue_degree), count)
    if remainder:
        raise ArithmeticError("Trace-kernel point-count quotient")
    return count, kernel


if __name__ == "__main__":
    check_group("S3", (1, 0, 2), False, (6, 6, 3, 3, 2), [1, 3])
    check_group("A4", (1, 0, 3, 2), True, (12, 4, 4, 1, 0), [1, 2, 0])
    check_group("A5", (1, 0, 3, 2, 4), True, (60, 60, 60, 60, 44))
    cubic = [1, 0, -1, -1]
    quartic = [1, -2, 2, 0, 2]
    if [len(roots_mod(cubic, p)) for p in (2, 3, 5, 59)] != [0, 0, 1, 3]:
        raise ArithmeticError("Splitting types in discriminant -23")
    if [len(roots_mod(quartic, p)) for p in (3, 13, 167)] != [1, 0, 4]:
        raise ArithmeticError("Splitting types in discriminant 3136")
    if roots_mod(quartic, 181) != [26, 28, 33, 96]:
        raise ArithmeticError("Quartic split prime in the same class as 13 mod 28")
    if roots_mod(cubic, 101) != [20, 89, 93] or roots_mod(cubic, 193):
        raise ArithmeticError("Cubic split and inert primes in one class mod 92")
    for p in (13, 181, 101, 193):
        if p % 4 != 1 or comb((p - 1) // 2, (p - 1) // 4) % p == 0:
            raise ArithmeticError("Hasse invariant at an ordinary test prime")
    if trace_kernel_count(13, 2, 4) != (8, 3200):
        raise ArithmeticError("Trace kernel at 13")
    if trace_kernel_count(181, 1, 4) != (200, 8000000):
        raise ArithmeticError("Trace kernel at 181")
    print("Splitting types and ordinary test pairs (13,181), (101,193) checked.")
    print("Trace-kernel point counts at 13 and 181: 3200 and 8000000.")
