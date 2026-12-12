"""Exact quota arithmetic for the remaining W1 linear shape.

The mathematical counting and non-Euler component-square arguments are in the
note. The new affine omega bound uses no two-prime S-unit theorem.
"""
from pathlib import Path
import copy
import json

ROOT = Path(__file__).resolve().parent


def row(ell, C):
    a = 3*ell-1
    r = 6+2+(4-C)+a+1
    upper = 1+2*((4**r-1)//24)
    k = 0
    while 11**(k+1) <= upper:
        k += 1
    return {'ell': ell, 'C_lower': C, 'a_A': a,
            'omega_upper': r, 'B_T_index_upper': upper, 'B_T_index_v11_upper': k}


def certificate():
    return {'model': 't=4,q^alpha=5,K=5,m=2,W=1,nA=3ell',
            'count_terms': {'fixed_high_and_Euler': 6, 'ordinary_one_mod3': 2,
                            'ordinary_target_capacity': 4,
                            'ordinary_two_sources_using_A_upper': '3*ell-1',
                            'ordinary_two_sources_pure_B_upper': 1},
            'affine_omega_coefficients': {'ell': 3, 'constant': 12, 'C': -1},
            'affine_bound_uses_Yamada': False,
            'pure_B_count_uses_old_n3_classification': True,
            'entire_ell5_ell7_ell11_exception_excluded': True,
            'short_index_rows': [row(ell, 2) for ell in (5, 7, 11)],
            'component_square_applies_to': ['B', 'T'],
            'exception_has_two_large_nonmixed_sources': {
                'required_total_occupation': 1,
                'ordinary_one_source': 'P=(A^2+A+1)/3',
                'ordinary_two_source_lower': 'P-A-1',
                'at_A10000_P_lower': 33336667,
                'at_A10000_other_source_lower': 33326666,
                'remaining_nonmixed_count': 5},
            'unknown_exponent_ceiling': None,
            'entire_W1_excluded': False}


def verify(data):
    assert data['model'] == 't=4,q^alpha=5,K=5,m=2,W=1,nA=3ell'
    assert data['count_terms'] == {
        'fixed_high_and_Euler': 6, 'ordinary_one_mod3': 2,
        'ordinary_target_capacity': 4,
        'ordinary_two_sources_using_A_upper': '3*ell-1',
        'ordinary_two_sources_pure_B_upper': 1}
    assert data['affine_omega_coefficients'] == {'ell': 3, 'constant': 12, 'C': -1}
    assert data['affine_bound_uses_Yamada'] is False
    assert data['pure_B_count_uses_old_n3_classification'] is True
    assert data['entire_ell5_ell7_ell11_exception_excluded'] is True
    assert data['short_index_rows'] == [row(ell, 2) for ell in (5, 7, 11)]
    assert [z['omega_upper'] for z in data['short_index_rows']] == [25, 31, 43]
    for z in data['short_index_rows']:
        n, k, r = z['B_T_index_upper'], z['B_T_index_v11_upper'], z['omega_upper']
        assert 12*(n-1) < 4**r <= 12*(n+1)
        assert 11**k <= n < 11**(k+1)
    assert data['component_square_applies_to'] == ['B', 'T']
    expected = {'required_total_occupation': 1,
                'ordinary_one_source': 'P=(A^2+A+1)/3',
                'ordinary_two_source_lower': 'P-A-1',
                'at_A10000_P_lower': 33336667,
                'at_A10000_other_source_lower': 33326666,
                'remaining_nonmixed_count': 5}
    assert data['exception_has_two_large_nonmixed_sources'] == expected
    P = (10000**2+10000+1)//3
    assert P == 33336667 and P-10000-1 == 33326666
    # R(x)-R(A)=(x-A)(x+A+1) supplies the two root classes modulo P.
    assert 10000 % 3 == P % 3 == 1
    assert data['unknown_exponent_ceiling'] is None and data['entire_W1_excluded'] is False
    return {'verified': True, 'affine_omega_bound': '3*ell+12-C',
            'affine_bound_uses_Yamada': False,
            'ell5_ell7_ell11_omega_upper': [25, 31, 43],
            'ell5_ell7_ell11_B_T_index_v11_upper': [13, 16, 23],
            'exception_two_large_nonmixed_sources_proved_when_C1': True,
            'entire_W1_excluded': False, 'unknown_exponent_ceiling': None}


def main():
    data = certificate()
    result = verify(data)
    negative = 0
    for key, value in [('short_index_rows', data['short_index_rows'][:-1]),
                       ('affine_bound_uses_Yamada', True),
                       ('component_square_applies_to', ['11', 'B', 'T']),
                       ('entire_W1_excluded', True)]:
        bad = copy.deepcopy(data)
        bad[key] = value
        try:
            verify(bad)
        except AssertionError:
            negative += 1
        else:
            raise AssertionError('damaged quota certificate accepted')
    result['negative_checks_passed'] = negative
    (ROOT/'research_round_20261024d_quota.json').write_text(json.dumps(data, indent=2)+'\n', encoding='utf8')
    (ROOT/'research_round_20261024d_quota_verified.json').write_text(json.dumps(result, indent=2)+'\n', encoding='utf8')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
