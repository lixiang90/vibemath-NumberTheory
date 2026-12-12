"""Independent, no-factorization certificate replay for configuration I.

Uses only Python's standard library and integer arithmetic. Does not import
SymPy, the generator, or the earlier ordinary-closure implementation.
"""
from fractions import Fraction as F
from math import gcd, isqrt, prod
from pathlib import Path
import json


def prime64(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    assert n < 2**64
    d, s = n-1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n-1):
            continue
        for j in range(s-1):
            x = x*x % n
            if x == n-1:
                break
        else:
            return False
    return True


def primes_small(a, b):
    return [n for n in range(a, b)
            if n >= 2 and all(n % p for p in range(2, isqrt(n)+1))]


def proper_power(n):
    if isqrt(n)**2 == n:
        return True
    for k in primes_small(3, n.bit_length()+1):
        lo, hi = 1, 1 << ((n.bit_length()+k-1)//k)
        while lo+1 < hi:
            mid = (lo+hi)//2
            if mid**k <= n:
                lo = mid
            else:
                hi = mid
        if lo**k == n or hi**k == n:
            return True
    return False


def strip(n, r):
    while n % r == 0:
        n //= r
    return n


def rejection(row, receiver):
    """Accept only an explicit necessary-condition contradiction.

    At most three ordinary 1 mod3 primes exist. If the final vacant target is
    filled by a non-power base, validity of N would force that base to be prime;
    no unconditional primality assertion about such a base is needed.
    """
    p = row['p']
    assert prime64(p) and p >= 97 and p != receiver
    ordinary = {p}
    ones = {p} if p % 3 == 1 else set()
    seen, loads = set(), {}
    for step in row['trace']:
        q = step['source']
        assert q in ordinary and q not in seen
        seen.add(q)
        sig = q*q+q+1
        assert sig == step['sigma']
        conditional = step.get('conditional_prime_power')
        if conditional:
            assert len(ones) == 2
            rem = sig
            for r in [3, receiver, *sorted(ones)]:
                rem = strip(rem, r)
            r, e = conditional['base'], conditional['exponent']
            assert r > 1 and e >= 1 and r**e == rem and not proper_power(r)
        outputs = [(int(r), int(e)) for r, e in step['outputs'].items()]
        assert all(r > 1 and e >= 1 for r, e in outputs)
        assert sig % prod(r**e for r, e in outputs) == 0
        for r, e in outputs:
            if r in (3, receiver):
                continue
            if r not in ordinary and (not conditional or r != conditional['base']):
                assert prime64(r)
            if r < 97 or r % 3 != 1:
                return True
            ordinary.add(r)
            ones.add(r)
            loads[r] = loads.get(r, 0)+e
            if len(ones) > 3 or loads[r] > 2:
                return True
        if 'unallocated_cofactor' in step:
            assert len(ones) == 3
            rem = sig
            for r in [3, receiver, *sorted(ones)]:
                rem = strip(rem, r)
            assert rem == step['unallocated_cofactor'] and rem > 1
            return True
    return False


def valuation(n, p):
    count = 0
    while n % p == 0:
        n //= p
        count += 1
    return count


def eligible(x):
    if x < 97 or x % 3 != 1:
        return False
    if x % 11 == 1:
        return True
    return (pow(x, 5, 11) == 1 and x % 5 != 1
            and valuation(x**4+x**3+x*x+x+1, 11) in (1, 2))


def main():
    data = json.loads(Path(__file__).with_name('configuration_i_closure_certificates.json').read_text(encoding='utf8'))
    assert data['imposed_high_exponent_ceiling'] is None
    big_primes = set()
    for cert in data['large_prime_certificates']:
        n = cert['p']
        fs = {int(p): int(e) for p, e in cert['p_minus_1_factors'].items()}
        assert n >= 2**64 and prod(p**e for p, e in fs.items()) == n-1
        assert all(prime64(p) and e >= 1 for p, e in fs.items())
        for p in fs:
            a = cert['bases'][str(p)]
            assert pow(a, n-1, n) == 1 and gcd(pow(a, (n-1)//p, n)-1, n) == 1
        big_primes.add(n)

    base = data['baseline_rows']
    assert [row['p'] for row in base] == primes_small(97, 3001)
    assert len(base) == 406 and all(rejection(row, 2) for row in base)
    cover = sorted({step['sigma'] for row in base if row['p'] < 751 for step in row['trace']})
    assert cover == data['cover_integers'] and len(cover) == 152
    assert set(map(int, data['cover_factorizations'])) == set(cover)
    cover_primes = set()
    for n in cover:
        fs = {int(p): int(e) for p, e in data['cover_factorizations'][str(n)].items()}
        assert all(e >= 1 and (p in big_primes or prime64(p)) for p, e in fs.items())
        assert prod(p**e for p, e in fs.items()) == n
        cover_primes.update(fs)
    assert len(cover_primes) == 177 and len(big_primes) == 2
    candidates = sorted({p for p in primes_small(97, 10000) if eligible(p)}
                        | {p for p in cover_primes if eligible(p)})
    assert candidates == data['candidate_X'] and len(candidates) == 269

    custom = {(item['X'], item['row']['p']): item['row'] for item in data['custom_rows']}
    assert len(custom) == len(data['custom_rows']) == 246
    required, kept = set(), []
    for x in candidates:
        for row in base:
            p = row['p']
            if p == x:
                continue
            if not any(step['sigma'] % x == 0 for step in row['trace']):
                # With no receiver divisor, every baseline inference is identical.
                continue
            required.add((x, p))
            actual = custom[(x, p)]
            if actual['reason'] == 'not excluded':
                # Keeping an unproved possibility can only enlarge the upper bound.
                kept.append([x, p])
            else:
                assert rejection(actual, x)
    assert set(custom) == required
    assert kept == data['conservatively_kept_pairs'] and len(kept) == 9
    assert all(sum(y == x for y, p in kept) <= 1 for x in candidates)
    assert min(x for x, p in kept) == 3169

    core = F(1331, 675)*F(3221, 3220)
    bounds = {
        'large_X_requires_ordinary_below751': core*F(10000, 9999)*F(751, 750)**10,
        'no_ordinary_below3001': core*F(97, 96)*F(3001, 3000)**10,
        'one_ordinary_below3001_and_X_at_least3169':
            core*F(3169, 3168)*F(97*97+97+1, 97*97)*F(3001, 3000)**9,
    }
    for key, v in bounds.items():
        recorded = data['exact_abundance_bounds'][key]
        assert v == F(recorded['num'], recorded['den']) and v.numerator < 2*v.denominator
    print('Independent replay PASSED: all prime certificates and complete factorization products;')
    print('406 baseline contradictions, exhaustive 269 candidates, 246 adapted rows, 9 kept pairs;')
    print('all three exact abundance upper bounds <2. No factorization or high exponent enumeration used.')


if __name__ == '__main__':
    main()
