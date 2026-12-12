"""Independent stdlib replay of the n15 low-pure-B occupation-two exclusion.

No discovery imports, factoring or unknown-exponent enumeration. Leading
coefficient congruences have their infinite proof in the accompanying note.
"""
from pathlib import Path
from math import isqrt, prod
import copy
import json

from verify_opn_branch_sieve import prime64

ROOT = Path(__file__).resolve().parent


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def times(x, y):
    # Z[sqrt(3)]
    return x[0]*y[0]+3*x[1]*y[1], x[0]*y[1]+x[1]*y[0]


def scale(x, c):
    return c*x[0], c*x[1]


def patterns():
    out = []
    for i, cap in ((1, 7), (2, 14)):
        for kind in ('one', 'both'):
            for b in range(cap+1):
                ds = range(b, cap-b+1) if kind == 'both' else [0]
                for d in ds:
                    if kind == 'both' and b == d:
                        continue
                    out.append((i, kind, b, d))
    return out


def integer_norm(i, kind, b, d):
    if i == 1:
        k = max(b, d)
        D = 3**k
        U, V = 3**(k-b), 3**(k-d)
        n = D*D-3*D*U+3*U*U
        if kind == 'both':
            n += -3*D*V+3*U*V+3*V*V
        return n
    k = (max(b, d)+1)//2
    D = 3**k
    def term(j):
        return (3**(k-j//2), 0) if j % 2 == 0 else (0, 3**(k-(j+1)//2))
    U, V = term(b), term(d)
    K = plus((D*D, 0), plus(scale(U, -3*D), scale(times(U, U), 3)))
    if kind == 'both':
        K = plus(K, plus(scale(V, -3*D), scale(plus(times(U, V), times(V, V)), 3)))
    return K[0]*K[0]-3*K[1]*K[1]


def verify(data):
    assert data['scope'] == 'W1,nA15,R(A)=3*B^i,C_total=2'
    assert data['minimum_A'] == 1000 and data['unknown_exponent_ceiling'] is None
    assert data['low_B_exponents'] == [1, 2]
    assert data['high_layer_single_ordinary_excluded'] is True
    # The two source pure-R3 uniqueness reductions have discriminants 24/105.
    assert data['pure_R3_uniqueness_discriminants'] == [24, 105]
    assert all(isqrt(n)**2 < n < (isqrt(n)+1)**2 for n in (24, 105))
    # R(H)^3-27 modulo R(A) is 27*(480A+887) for H mod R=-5A.
    # Independently reduce in Z[A]/(A^2+A+1).
    def r_mul(x, y):
        a,b=x; c,d=y
        return a*c-b*d, a*d+b*c-b*d
    rp = (-24, -30)
    cube = r_mul(r_mul(rp, rp), rp)
    assert (cube[0]-27, cube[1]) == (27*887, 27*480)
    constant = 480**2-480*887+887**2
    assert constant == 591409 == 7*13*67*97
    assert data['single_ordinary_B_candidates'] == [97]
    for i, disc in zip((1,2), data['single_ordinary_discriminants']):
        assert disc == 12*97**i-3
        assert isqrt(disc)**2 < disc < (isqrt(disc)+1)**2
    # Sharp elementary exponent-sum bounds for the double ordinary layer.
    assert data['double_ordinary_B_exponent_sum_upper'] == {'1': 7, '2': 14}
    assert 4*1000**2 > 3**8 and 16*1000**2 > 3**15
    # Independent polynomial first-coefficient check: expand the norm identity
    # with H=1-X+O(X^2), s=s1*X+O(X^2), t=t1*X+O(X^2).
    # Its X^2 coefficient is 3+s1^2+t1^2+s1*t1-3*s1-3*t1.
    # Sparse polynomials in (X,s1,t1,h2,s2,t2), truncated only in X.
    # These are exact symbolic identities, not an A/exponent cutoff.
    zero = (0,0,0,0,0,0)
    def padd(*args):
        out = {}
        for a in args:
            for m,c in a.items(): out[m] = out.get(m,0)+c
        return {m:c for m,c in out.items() if c}
    def pscale(a,c): return {m:v*c for m,v in a.items() if v*c}
    def pmul(a,b):
        out={}
        for m,c in a.items():
            for n,d in b.items():
                k=tuple(x+y for x,y in zip(m,n))
                if k[0] <= 2: out[k]=out.get(k,0)+c*d
        return {m:c for m,c in out.items() if c}
    one={zero:1}
    H={zero:1,(1,0,0,0,0,0):-1,(2,0,0,1,0,0):1}
    s={(1,1,0,0,0,0):1,(2,0,0,0,1,0):1}
    t={(1,0,1,0,0,0):1,(2,0,0,0,0,1):1}
    U=padd(pmul(padd(s,pscale(one,-1)),padd(t,pscale(one,-1))),
           pscale(pmul(H,padd(H,one)),-1))
    expr=padd(pmul(U,U),pmul(H,U),
              pmul(pmul(H,H),padd(pscale(one,2),pscale(H,-2),pscale(s,-1),pscale(t,-1))))
    assert expr == {(2,0,0,0,0,0):3,(2,2,0,0,0,0):1,
                    (2,0,2,0,0,0):1,(2,1,1,0,0,0):1,
                    (2,1,0,0,0,0):-3,(2,0,1,0,0,0):-3}
    assert data['leading_coefficient'] == [3, 1, 1, 1, -3, -3]
    rows = data['norm_rows']
    assert [(r['i'],r['kind'],r['b'],r['d']) for r in rows] == patterns()
    candidates = set()
    for row in rows:
        i, kind, b, d = row['i'], row['kind'], row['b'], row['d']
        n = integer_norm(i, kind, b, d)
        assert n > 0 and row['integer_norm'] == n
        fs = {int(p): e for p,e in row['factors'].items()}
        assert all(e >= 1 and p < 2**64 and prime64(p) for p,e in fs.items())
        assert prod(p**e for p,e in fs.items()) == n
        possible = sorted(p for p in fs if p >= 1000 and p % 3 == 1)
        assert possible == row['candidate_A']
        candidates.update((i,p) for p in possible)
    assert [(r['i'],r['A']) for r in data['candidate_closures']] == sorted(candidates)
    for row in data['candidate_closures']:
        i,A = row['i'], row['A']
        M = (A*A+A+1)//3
        assert M*3 == A*A+A+1
        if i == 1:
            assert row['rule'] == 'B_composite'
            q = row['factor']
            assert 1 < q < M and M % q == 0
        else:
            assert row['rule'] == 'B_not_integer'
            q = row['floor_sqrt']
            assert q*q < M < (q+1)**2
    assert data['entire_low_pure_B_C2_excluded'] is True
    assert data['entire_nA15_excluded'] is False
    return {'verified': True, 'norm_patterns': len(rows),
            'double_ordinary_candidate_closures': len(candidates),
            'entire_low_pure_B_C2_excluded': True,
            'single_ordinary_shape_excluded_even_without_C2': True,
            'entire_nA15_excluded': False, 'unknown_exponent_ceiling': None}


def main():
    data = json.loads((ROOT/'research_round_20261024e_low_c2.json').read_text(encoding='utf8'))
    result = verify(data)
    negatives = 0
    for kind in ('missing_norm', 'missing_candidate', 'fake_norm', 'false_global'):
        bad = copy.deepcopy(data)
        if kind == 'missing_norm': bad['norm_rows'].pop()
        elif kind == 'missing_candidate': bad['candidate_closures'].pop()
        elif kind == 'fake_norm': bad['norm_rows'][0]['integer_norm'] += 1
        else: bad['entire_nA15_excluded'] = True
        try:
            verify(bad)
        except AssertionError:
            negatives += 1
        else:
            raise AssertionError('damaged low-pure-B certificate accepted')
    result['negative_checks_passed'] = negatives
    (ROOT/'research_round_20261024e_low_c2_verified.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
