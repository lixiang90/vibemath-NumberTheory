"""Exact bounded tests for questions 9 and 10. Requires numpy and numba.

python -B check_joint_height.py --limit 100000000 --digits 100 --output joint-check.json
The x bound is 10**digits inclusive. The y variable ranges over primes.
"""
import argparse
import json
from math import isqrt
from pathlib import Path

import numpy as np
from numba import njit


@njit
def powmod(x, e, p):
    out = 1
    while e:
        if e % 2:
            out = out * x % p
        x = x * x % p
        e //= 2
    return out


@njit
def profiles(limit):
    # At limit <= 10**9, products in the compiled part fit signed 64 bits.
    # index[y] = 0 for composites and 1 + its position for primes.
    index = np.ones(limit + 1, dtype=np.int32)
    index[:2] = 0
    q = 2
    while q*q <= limit:
        if index[q] != 0:
            for j in range(q*q, limit+1, q):
                index[j] = 0
        q += 1
    count = 0
    for i in range(2, limit+1):
        if index[i]:
            count += 1
            index[i] = count
    ys = np.empty(count, dtype=np.int64)
    rem = np.empty(count, dtype=np.int64)
    fac = np.zeros((count, 2), dtype=np.int64)
    exp = np.zeros((count, 2), dtype=np.int32)
    omega = np.zeros(count, dtype=np.int32)
    single = np.zeros(count, dtype=np.int32)
    for i in range(2, limit+1):
        j = index[i] - 1
        if j >= 0:
            ys[j] = i
            rem[j] = i*i + i + 1
    for q in ys:
        if q == 3:
            first, branches = 1, 1
        elif q % 3 == 1:
            base = 2
            first = powmod(base, (q-1)//3, q)
            while first == 1:
                base += 1
                first = powmod(base, (q-1)//3, q)
            branches = 2
        else:
            continue
        for k in range(branches):
            root = first if k == 0 else q-1-first
            assert (root*root+root+1) % q == 0
            for y in range(root, limit+1, q):
                j = index[y] - 1
                if j < 0:
                    continue
                e = 0
                while rem[j] % q == 0:
                    rem[j] //= q
                    e += 1
                assert e > 0
                if e == 1:
                    single[j] += 1
                if omega[j] < 2:
                    fac[j, omega[j]] = q
                    exp[j, omega[j]] = e
                omega[j] += 1
    for j in range(count):
        # No two primes exceeding limit can divide F(y) with multiplicity.
        if rem[j] != 1:
            assert rem[j] > limit
            if omega[j] < 2:
                fac[j, omega[j]] = rem[j]
                exp[j, omega[j]] = 1
            omega[j] += 1
            single[j] += 1
    return ys, fac, exp, omega, single


def F(x):
    return x*x+x+1


def classify(x, y, p, a, b, r, c=1):
    assert a > b > 0 and x > y > 0 and p > 3
    assert F(x) == c*p**a*r and F(y) == c*p**b*r
    M, N = x-y, x+y+1
    if M % p:
        M, N = N, M
    assert M % p**b == 0 and N % p != 0
    t = p**(a-b)
    assert M*N == c*p**b*r*(t-1)
    if M % (p**b*r) == 0:
        assert c*(t-1) % N == 0
        return {"side": "same", "M": M, "N": N}
    assert N % r == 0
    u, z = M//p**b, N//r
    assert u*z == c*(t-1) and z % p
    D = r*z*z-c*p**b*(t+1)
    assert D*D+3*z*z == 4*c*c*p**(a+b)
    return {"side": "split", "M": M, "N": N, "u": u, "z": z, "D": D}


def cases(one, two):
    p, b = one
    q, e = two
    if not q:
        if b >= 2 and p > 3:
            yield p, b-1, p
    else:
        if e == 1 and p > 3:
            yield p, b, q
        if b == 1 and q > 3:
            yield q, e, p


def crosscheck():
    # Independent trial division, no cyclotomic root sieve in this check.
    limit = 5000
    ys, fac, exp, omega, single = profiles(limit)
    def factor(n):
        out = []
        q = 2
        while q*q <= n:
            if n % q == 0:
                e = 0
                while n % q == 0:
                    n //= q
                    e += 1
                out.append((q, e))
            q += 1
        if n > 1:
            out.append((n, 1))
        return out
    assert list(ys) == [y for y in range(2, limit+1) if factor(y) == [(y, 1)]]
    for j, y in enumerate(ys):
        fs = factor(F(int(y)))
        assert len(fs) == omega[j] and sum(e == 1 for _, e in fs) == single[j]
        assert fs[:2] == list(zip(fac[j], exp[j]))[:min(2, len(fs))]
    return [classify(*z) for z in [(30, 11, 7, 2, 1, 19),
                                     (9353, 462, 409, 2, 1, 523)]]


def search(limit, digits):
    checks = crosscheck()
    ys, fac, exp, omega, single = profiles(limit)
    bound = F(10**digits)
    # A square survives every one of these reductions. All final checks are
    # performed with arbitrary-precision integers, including the loop bound.
    modulus = 64*9*5*7*11
    squares = bytearray(modulus)
    for i in range(modulus):
        squares[(i*i) % modulus] = 1
    tested = valid = 0
    hits = []
    for j in np.flatnonzero(omega <= 2):
        y = int(ys[j])
        pairs = [(int(fac[j,k]), int(exp[j,k])) for k in (0, 1)]
        for p, b, r in cases(*pairs):
            valid += 1
            assert p**b*r == F(y)
            a, v = b+1, F(y)*p
            while v <= bound:
                tested += 1
                s = 4*v-3
                if squares[s % modulus]:
                    w = isqrt(s)
                    if w*w == s:
                        x = (w-1)//2
                        assert F(x) == v
                        hits.append(dict(x=x, y=y, p=p, r=r, a=a, b=b,
                                         **classify(x, y, p, a, b, r)))
                v *= p
                a += 1
    return dict(prime_y_max=limit, integer_x_max=10**digits, prime_y_count=len(ys),
                squarefull_y=ys[single == 0].tolist(), assignments=valid,
                discriminants_tested=tested, hits=hits, reference_examples=checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limit", type=int, default=10**8)
    parser.add_argument("--digits", type=int, default=100)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if not 2 <= args.limit <= 10**9 or not 1 <= args.digits <= 1000:
        parser.error("expected 2 <= limit <= 10**9 and 1 <= digits <= 1000")
    if not __debug__:
        parser.error("use Python without -O so that cross-checks run")
    summary = json.dumps(search(args.limit, args.digits), indent=2) + "\n"
    if args.output:
        args.output.write_text(summary, encoding="utf-8")
    print(summary, end="")
