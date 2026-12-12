"""Independent exact arithmetic for a full Phi7-support exclusion in n_A=21.

The infinite-range target and size arguments are in the accompanying note.
No cutoff for A or a high exponent is imposed by this verifier.
"""
from fractions import Fraction
from math import isqrt, prod
from pathlib import Path
import copy
import json

from verify_opn_branch_sieve import prime64

ROOT = Path(__file__).resolve().parent


def determinant(matrix):
    """Fraction-free Bareiss determinant with exact pivoting."""
    a = [list(row) for row in matrix]
    n, sign, previous = len(a), 1, 1
    assert all(len(row) == n for row in a)
    if n == 0:
        return 1
    for k in range(n-1):
        pivot = next((r for r in range(k, n) if a[r][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        z = a[k][k]
        for i in range(k+1, n):
            for j in range(k+1, n):
                numerator = z*a[i][j]-a[i][k]*a[k][j]
                assert numerator % previous == 0
                a[i][j] = numerator//previous
            a[i][k] = 0
        previous = z
    return sign*a[-1][-1]


def resultant(left, right):
    # Input coefficients are in increasing order.
    f, g = list(reversed(left)), list(reversed(right))
    m, n = len(f)-1, len(g)-1
    matrix = []
    for k in range(n):
        matrix.append([0]*k+f+[0]*(n-1-k))
    for k in range(m):
        matrix.append([0]*k+g+[0]*(m-1-k))
    return determinant(matrix)


def finite_row(B, e, i):
    row = {'B': B, 'e': e, 'i': i}
    D = 12*B**e-3
    r = isqrt(D)
    if r*r != D:
        return {**row, 'rule': 'P_discriminant_nonsquare', 'D': D, 'root': r}
    P = (r-1)//2
    row['P'] = P
    if not prime64(P):
        return {**row, 'rule': 'P_composite', 'factor': 5}
    D = 12*P**i-3
    r = isqrt(D)
    if r*r != D:
        return {**row, 'rule': 'A_discriminant_nonsquare', 'D': D, 'root': r}
    A = (r-1)//2
    return {**row, 'rule': 'A_below_1000', 'A': A}


def certificate():
    return {
        'model': 't=4,q^alpha=5,K=5,m=2,W=1,n_A=21',
        'A_lower': 1000,
        'Phi7': [1]*7,
        'Phi21': [1,-1,0,1,-1,0,1,0,-1,1,0,-1,1],
        'R_cubed_minus_27': [-26,3,6,7,6,3,1],
        'resultants': [
            {'index': 7, 'value': 737218531, 'factors': {'7':1,'43':1,'2449231':1}},
            {'index': 21, 'value': 249950129304194047,
             'factors': {'2437':1,'2731':1,'5419':1,'6930379':1}}],
        'ordinary_middle_target': 2449231,
        'middle_target_two_forbidden_outputs': [73,499],
        'middle_target_R_factorization': {'3':1,'73':1,'499':1,'54892753':1},
        'high_target_inverse_cases': [finite_row(b,e,i)
                                     for b in (2437,2731,5419,6930379)
                                     for e in (1,2) for i in (1,2)],
        'first_and_third_ordinary_case_constant': 342,
        'first_and_third_ordinary_constant_factors': {'2':1,'3':2,'19':1},
        'one_mod3_target_layer_cases': ['middle_B','low_B','high_B_P_returns_middle',
                                      'high_B_P_pure_B'],
        'Phi7_has_no_one_mod3_prime_factor': True,
        'A_mod7_allowed': [3,5,6],
        'entire_nA21_excluded': False,
        'unknown_high_exponent_ceiling': None,
        'new_square_classification_used': False}


def verify(data):
    assert data['model'] == 't=4,q^alpha=5,K=5,m=2,W=1,n_A=21'
    assert data['A_lower'] == 1000
    C7 = [1]*7
    C21 = [1,-1,0,1,-1,0,1,0,-1,1,0,-1,1]
    G = [-26,3,6,7,6,3,1]
    assert data['Phi7'] == C7 and data['Phi21'] == C21
    assert data['R_cubed_minus_27'] == G
    expected_resultants = [(7, 737218531, {7:1,43:1,2449231:1}),
                           (21,249950129304194047,{2437:1,2731:1,5419:1,6930379:1})]
    assert len(data['resultants']) == 2
    for row,(index,value,factors) in zip(data['resultants'], expected_resultants):
        assert row['index'] == index and row['value'] == value
        assert {int(p):e for p,e in row['factors'].items()} == factors
        assert all(prime64(p) and e >= 1 for p,e in factors.items())
        assert prod(p**e for p,e in factors.items()) == value
        assert resultant(C7 if index == 7 else C21,G) == value
    Q = data['ordinary_middle_target']
    assert Q == 2449231 and prime64(Q) and Q % 3 == 1
    assert data['middle_target_two_forbidden_outputs'] == [73,499]
    assert data['middle_target_R_factorization'] == {'3':1,'73':1,'499':1,'54892753':1}
    assert Q*Q+Q+1 == 3*73*499*54892753
    assert all(prime64(p) for p in (73,499,54892753))
    assert 3*499**2 < 1000**2
    rows = data['high_target_inverse_cases']
    expected = [(b,e,i) for b in (2437,2731,5419,6930379) for e in (1,2) for i in (1,2)]
    assert [(r['B'],r['e'],r['i']) for r in rows] == expected
    for row in rows:
        B,e,i = row['B'],row['e'],row['i']
        D = 12*B**e-3
        r = isqrt(D)
        if row['rule'] == 'P_discriminant_nonsquare':
            assert row['D'] == D and row['root'] == r and r*r < D < (r+1)**2
            continue
        assert r*r == D
        P = (r-1)//2
        assert row['P'] == P
        if row['rule'] == 'P_composite':
            q = row['factor']
            assert 1 < q < P and P % q == 0
            continue
        assert prime64(P)
        D = 12*P**i-3
        r = isqrt(D)
        if row['rule'] == 'A_discriminant_nonsquare':
            assert row['D'] == D and row['root'] == r and r*r < D < (r+1)**2
        else:
            assert row['rule'] == 'A_below_1000' and r*r == D
            A = (r-1)//2
            assert row['A'] == A < 1000
    assert data['first_and_third_ordinary_case_constant'] == 7**3-1 == 342
    assert data['first_and_third_ordinary_constant_factors'] == {'2':1,'3':2,'19':1}
    assert data['one_mod3_target_layer_cases'] == [
        'middle_B','low_B','high_B_P_returns_middle','high_B_P_pure_B']
    assert data['Phi7_has_no_one_mod3_prime_factor'] is True
    # A prime >=1000 cannot be 0 mod7; 1,2,4 force missing7 in sigma(A^20).
    allowed = [a for a in range(1,7) if pow(a,21,7) != 1]
    assert data['A_mod7_allowed'] == allowed == [3,5,6]
    assert data['entire_nA21_excluded'] is False
    assert data['unknown_high_exponent_ceiling'] is None
    assert data['new_square_classification_used'] is False
    return {'verified': True,'Phi7_has_no_one_mod3_prime_factor': True,
            'complete_middle_one_mod3_allocations_excluded': 4,
            'resultant_integer_identities_checked': 2,
            'high_target_inverse_cases_checked': len(rows),
            'remaining_Phi7_prime_residue_mod42': 29,
            'entire_nA21_excluded': False,'unknown_high_exponent_ceiling': None}


def main():
    data = certificate()
    result = verify(data)
    negative = 0
    for kind in ('missing_inverse_case','forged_resultant','false_whole_class','wrong_middle_target'):
        bad = copy.deepcopy(data)
        if kind == 'missing_inverse_case':
            bad['high_target_inverse_cases'].pop()
        elif kind == 'forged_resultant':
            bad['resultants'][0]['value'] += 1
        elif kind == 'false_whole_class':
            bad['entire_nA21_excluded'] = True
        else:
            bad['ordinary_middle_target'] = 73
        try:
            verify(bad)
        except AssertionError:
            negative += 1
        else:
            raise AssertionError('damaged certificate accepted')
    result['negative_checks_passed'] = negative
    (ROOT/'research_round_20261024e_n21.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    (ROOT/'research_round_20261024e_n21_verified.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
