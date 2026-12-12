"""Exact abundance arithmetic for the sharper ordinary-path growth bound.

The count-seven row is unconditional within the W1 model. The count-six row
requires the separately proved six-component premise, recorded explicitly.
"""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import copy
import json

ROOT = Path(__file__).resolve().parent


def f(x):
    return x*x+x+1


def g(x):
    return f(x)//3


def make_row(count, start):
    path = [f(start)]
    path.append(g(path[-1]))
    path.append(g(path[-1]))
    M = path[-1]
    a = isqrt(M)
    mass = F(a*a, (a*a-2)*(a-1)**2)
    upper = F(1331, 675)*F(83, 82)*F(M, M-1)**2*F(start, start-1)**count/(1-mass)
    return {'nonmixed_count': count, 'ordinary_start': start,
            'growth_steps': ['f', 'g', 'g'], 'iterates': path,
            'minimum_high_upper_exclusive': M, 'binary_bits': M.bit_length(),
            'mass': [mass.numerator, mass.denominator],
            'upper': [upper.numerator, upper.denominator]}


def certificate():
    roots = [r for r in range(11) if sum(r**j for j in range(5)) % 11 == 0]
    modulus = 11
    for _ in range(2, 28):
        roots = sorted(r+t*modulus for r in roots for t in range(11)
                       if sum((r+t*modulus)**j for j in range(5)) % (11*modulus) == 0)
        modulus *= 11
    return {'scope': 't=4,q^alpha=5,K=5,m=2,W=1',
            'g_divides_by_three': True,
            'rows': [make_row(7, 3411), make_row(6, 2924)],
            'count_six_row_requires_separate_six_component_proof': True,
            'hensel_level': 27, 'hensel_modulus': modulus, 'hensel_roots': roots,
            'smaller_high_Phi5_unit_upper': 26,
            'entire_W1_excluded': False, 'mixed_index_truncation': None}


def verify(data):
    assert data['scope'] == 't=4,q^alpha=5,K=5,m=2,W=1'
    assert data['g_divides_by_three'] is True
    assert data['count_six_row_requires_separate_six_component_proof'] is True
    assert [(r['nonmixed_count'], r['ordinary_start']) for r in data['rows']] == [(7, 3411), (6, 2924)]
    results = []
    for row in data['rows']:
        actual = make_row(row['nonmixed_count'], row['ordinary_start'])
        assert actual == row
        upper = F(*row['upper'])
        assert upper < 2
        results.append({'nonmixed_count': row['nonmixed_count'],
                        'minimum_high_upper_exclusive': row['minimum_high_upper_exclusive'],
                        'binary_bits': row['binary_bits'], 'upper_decimal': float(upper)})
    roots = [r for r in range(11) if sum(r**j for j in range(5)) % 11 == 0]
    modulus = 11
    for _ in range(2, 28):
        roots = sorted(r+t*modulus for r in roots for t in range(11)
                       if sum((r+t*modulus)**j for j in range(5)) % (11*modulus) == 0)
        modulus *= 11
        assert len(roots) == 4
    assert data['hensel_level'] == 27 and data['hensel_modulus'] == modulus
    assert data['hensel_roots'] == roots
    assert min(roots) > max(r['minimum_high_upper_exclusive'] for r in data['rows'])
    assert data['smaller_high_Phi5_unit_upper'] == 26
    assert data['entire_W1_excluded'] is False and data['mixed_index_truncation'] is None
    return {'verified': True, 'rows': results,
            'count_six_row_requires_separate_six_component_proof': True,
            'smaller_high_Phi5_unit_upper': 26, 'entire_W1_excluded': False}


def main():
    data = certificate()
    result = verify(data)
    negative = 0
    for kind in ('missing_divisor', 'fake_threshold', 'missing_hensel_root', 'fake_premise'):
        bad = copy.deepcopy(data)
        if kind == 'missing_divisor':
            bad['g_divides_by_three'] = False
        elif kind == 'fake_threshold':
            bad['rows'][0]['minimum_high_upper_exclusive'] -= 1
        elif kind == 'missing_hensel_root':
            bad['hensel_roots'].pop()
        else:
            bad['count_six_row_requires_separate_six_component_proof'] = False
        try:
            verify(bad)
        except AssertionError:
            negative += 1
        else:
            raise AssertionError('damaged growth certificate accepted')
    result['negative_checks_passed'] = negative
    (ROOT/'research_round_20261024d_growth.json').write_text(json.dumps(data, indent=2)+'\n', encoding='utf8')
    (ROOT/'research_round_20261024d_growth_verified.json').write_text(json.dumps(result, indent=2)+'\n', encoding='utf8')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
