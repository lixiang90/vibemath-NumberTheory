"""Replay all new weight-subclass certificates and the exhaustive case split.

The accompanying mathematical notes prove the infinite-range reductions.
This standard-library coordinator checks integer identities, finite exceptions,
complete source covers, exact abundance and consistent logical scope.
"""
from hashlib import sha256
from pathlib import Path
import copy
import json

from verify_research_round_20261024c_W20 import verify as verify20
from research_round_20261024c_W20_general import verify as verify_general
from research_round_20261024c_W11 import verify as verify11
from verify_research_round_20261024c_W1 import verify as verify313

ROOT = Path(__file__).resolve().parent


def read(name):
    return json.loads((ROOT/name).read_text(encoding='utf8'))


def verify_partition(data):
    assert data['model'] == 't=4,q^alpha=5,K=5,m=2'
    assert data['unknown_exponent_ceiling'] is None
    assert data['prior_weight_upper'] == 2
    old = {(a, b) for a in range(3) for b in range(3) if a+b <= 2}
    assert list(map(tuple, data['prior_pairs'])) == sorted(old)
    closed = {tuple(r['pair']): r['rule'] for r in data['closed_pairs']}
    assert closed == {(0, 2): 'W20_with_sources_interchanged',
                      (1, 1): 'three_target_W11_structure',
                      (2, 0): 'W20_integer_Bezout'}
    remaining = sorted(old-set(closed))
    assert data['remaining_pairs'] == list(map(list, remaining))
    assert data['remaining_W_upper'] == max(a+b for a, b in remaining) == 1
    assert data['ordinary_1mod3_lower'] == min(3-a-b for a, b in remaining) == 2
    assert len(data['W1_shape_cases']) == 2
    for case, degree in zip(data['W1_shape_cases'], (1, 2)):
        assert case['index_shape'] == ('3*ell' if degree == 1 else '3*ell^2')
        assert case['ell_prime'] is True and case['ell_not'] == 3
        # One fixed high target plus two ordinary targets are available.
        # Each of the 1+degree different 3-divisible orders needs a different
        # target, so at least degree ordinary valuation units are used.
        occupied = (1+degree)-1
        assert case['ordinary_targets_used_at_least'] == occupied
        u = 2
        assert case['omega_upper'] == 6+u+(2*u-occupied)+62
        assert case['nonmixed_ordinary_upper'] == u+(2*u-occupied)+2
    assert data['A313_high_source_index3_forbidden'] is True
    assert data['entire_W2_excluded'] is True
    assert data['entire_W1_excluded'] is False and data['entire_m2_excluded'] is False
    return remaining


def verify(data):
    proof20 = verify20(read('research_round_20261024c_W20_certificates.json'))
    general = verify_general(read('research_round_20261024c_W20_general.json'))
    proof11 = verify11(read('research_round_20261024c_W11.json'))
    fixed313 = verify313(read('research_round_20261024c_W1_certificates.json'))
    assert proof20['new_dependency_on_Nagell'] is False
    assert general['new_Nagell_dependency'] is False and proof11['no_Nagell_dependency'] is True
    assert proof11['entire_W11_case_excluded'] is True
    assert fixed313['entire_A313_W1_excluded'] is True
    remaining = verify_partition(data)
    return {'verified': True, 'entire_W2_excluded': True,
            'remaining_weight_pairs': remaining, 'remaining_W_upper': 1,
            'ordinary_1mod3_lower': 2, 'W1_omega_upper': 73,
            'W1_square_shape_omega_upper': 72,
            'A313_high_index3_forbidden': True,
            'A313_abundance_upper': fixed313['upper'],
            'A313_abundance_upper_decimal': fixed313['upper_decimal'],
            'ordinary_source_rows_checked': fixed313['ordinary_rows'],
            'W2_proofs_use_Nagell_classification': False,
            'entire_W1_excluded': False, 'entire_m2_excluded': False,
            'unknown_exponent_ceiling': None}


if __name__ == '__main__':
    data = read('opn_m2_weight_classification_certificates.json')
    result = verify(data)
    rejected = 0
    for key, value in [('closed_pairs', data['closed_pairs'][:-1]),
                       ('remaining_pairs', [[0, 0]]),
                       ('entire_m2_excluded', True),
                       ('unknown_exponent_ceiling', 1000000)]:
        bad = copy.deepcopy(data)
        bad[key] = value
        try:
            verify_partition(bad)
        except AssertionError:
            rejected += 1
        else:
            raise AssertionError('incomplete or false case split accepted')
    result['partition_negative_checks_passed'] = rejected
    names = ('opn_m2_weight_classification_certificates.json',
             'research_round_20261024c_W20_certificates.json',
             'research_round_20261024c_W20_general.json',
             'research_round_20261024c_W11.json',
             'research_round_20261024c_W1_certificates.json')
    result['certificate_sha256'] = {n: sha256((ROOT/n).read_bytes()).hexdigest() for n in names}
    (ROOT/'opn_m2_weight_classification_verified.json').write_text(
        json.dumps(result, indent=2)+'\n', encoding='utf8')
    print(json.dumps(result, indent=2))
