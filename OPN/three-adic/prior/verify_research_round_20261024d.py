"""Replay round d certificates and check the precise remaining W=1 scope.

Mathematical infinite-range arguments are supplied in the accompanying notes.
This coordinator replays the independent finite verifiers, verifies the source
manifest, and rejects accidental overclaims when combining the reductions.
"""
from hashlib import sha256
from pathlib import Path
import copy
import json

from verify_opn_m2_weight_classification import verify as verify_prior
from research_round_20261024d_square import verify as verify_square
from research_round_20261024d_square_general import verify as verify_general
from verify_research_round_20261024d_coverage import verify as verify_coverage
from research_round_20261024d_linear import verify as verify_linear
from research_round_20261024d_power_gap import verify as verify_gap
from research_round_20261024d_quota import verify as verify_quota
from verify_research_round_20261024d_exception_cover import verify_cover
from research_round_20261024d_growth import verify as verify_growth

ROOT = Path(__file__).resolve().parent
CERTIFICATES = (
    'opn_m2_weight_classification_certificates.json',
    'research_round_20261024d_square.json',
    'research_round_20261024d_square_general.json',
    'research_round_20261024d_coverage_certificates.json',
    'research_round_20261024d_linear.json',
    'research_round_20261024d_power_gap.json',
    'research_round_20261024d_quota.json',
    'research_round_20261024d_exception_cover_certificates.json',
    'research_round_20261024d_exception_inverse_pool.json',
    'research_round_20261024d_growth.json')
CHECKERS = (
    'verify_research_round_20261024d.py',
    'research_round_20261024d_square.py',
    'research_round_20261024d_square_general.py',
    'verify_research_round_20261024d_coverage.py',
    'research_round_20261024d_linear.py',
    'research_round_20261024d_power_gap.py',
    'research_round_20261024d_quota.py',
    'verify_research_round_20261024d_exception_cover.py',
    'verify_opn_exception_inverse.py',
    'research_round_20261024d_growth.py')


def read(name):
    return json.loads((ROOT/name).read_text(encoding='utf8'))


def verify_claims(data):
    assert data['model'] == 't=4,q^alpha=5,K=5,m=2'
    assert data['focused_weight'] == 1
    assert data['weighted_source_A_is_size_ordered'] is False
    assert data['prior_entire_W2_excluded'] is True
    assert data['entire_square_shape_excluded'] is True
    assert data['remaining_W1_shapes'] == ['3*ell']
    assert data['weighted_A_lower'] == 1000
    assert data['minimum_high_upper_exclusive'] == 198175286777408591467412701
    assert data['weighted_A_has_uniform_upper'] is False
    assert data['general_W1_bounds'] == {'omega_upper': 72, 'nonmixed_upper': 6}
    assert data['entire_seven_component_pure_chain_exception_excluded'] is True
    assert data['remaining_general_affine_omega_bound'] == '3*ell+10'
    # Gap inequalities plus A>=10000 rule out the smaller prime indices.
    for ell in (5, 7, 11, 13, 17, 19):
        assert 27**((ell+1)//2) < 10000**4
    for ell in (5, 7, 11):
        assert 27**ell < 10000**4
    assert data['A_active_eleven_bounds'] == {'omega_upper': 72, 'nonmixed_upper': 6}
    assert data['smaller_high_Phi5_unit_upper'] == 26
    assert data['short_index_omega_upper'] == {'15': 25, '21': 31, '33': 43}
    assert data['old_Nagell_exponent_two_used'] is True
    assert data['new_Brauer_dependency'] is False
    assert data['unknown_exponent_ceiling'] is None
    assert data['mixed_index_truncation'] is None
    assert data['entire_W1_excluded'] is False
    assert data['entire_m2_excluded'] is False
    assert data['global_OPN_nonexistence_proved'] is False


def verify(data):
    verify_claims(data)
    expected = set(CERTIFICATES+CHECKERS)
    assert set(data['source_sha256']) == expected
    for name, digest in data['source_sha256'].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest() == digest, name
    prior = verify_prior(read(CERTIFICATES[0]))
    square = verify_square(read(CERTIFICATES[1]))
    general = verify_general(read(CERTIFICATES[2]))
    coverage = verify_coverage(read(CERTIFICATES[3]))
    linear = verify_linear(read(CERTIFICATES[4]))
    gap = verify_gap(read(CERTIFICATES[5]))
    quota = verify_quota(read(CERTIFICATES[6]))
    exception_data = read(CERTIFICATES[7])
    assert exception_data['inverse_certificate'] == CERTIFICATES[8]
    exception = verify_cover(exception_data)
    growth = verify_growth(read(CERTIFICATES[9]))
    assert prior['entire_W2_excluded'] and prior['remaining_W_upper'] == 1
    assert square['entire_square_shape_excluded']
    assert general['general_square_shape_excluded']
    assert coverage['entire_A_below_1000_excluded'] and coverage['closed_A_count'] == 72
    assert coverage['uniform_bound']['first_high_upper'] > data['minimum_high_upper_exclusive']
    assert coverage['uniform_bound']['first_high_Phi5_unit_upper'] == 27
    assert linear['exceptional_source_necessary_lower'] == 10000
    assert gap['entire_ell5_ell11_exception_excluded']
    assert quota['ell5_ell7_ell11_omega_upper'] == [25, 31, 43]
    assert exception['entire_exceptional_pure_chain_excluded']
    six_component = next(r for r in growth['rows'] if r['nonmixed_count'] == 6)
    assert six_component['minimum_high_upper_exclusive'] == data['minimum_high_upper_exclusive']
    assert growth['smaller_high_Phi5_unit_upper'] == 26
    return {
        'verified': True, 'entire_W2_excluded': True,
        'entire_W1_square_shape_excluded': True,
        'general_four_target_square_shape_excluded': True,
        'remaining_W1_shapes': ['3*ell'], 'weighted_A_lower': 1000,
        'A_below_1000_closed_count': coverage['closed_A_count'],
        'covered_other_high_cases': coverage['other_high_cases'],
        'ordinary_row_replays': coverage['ordinary_row_replays'],
        'minimum_high_upper_exclusive': data['minimum_high_upper_exclusive'],
        'smaller_high_Phi5_unit_upper': 26,
        'general_W1_bounds': data['general_W1_bounds'],
        'remaining_general_affine_omega_bound': '3*ell+10',
        'entire_seven_component_pure_chain_exception_excluded': True,
        'exception_receiver_pool_size': exception['certified_receiver_primes'],
        'exception_role_records_checked': exception['inverse_replay']['records'],
        'exception_e_branches_closed': exception['inverse_replay']['e_branches'],
        'exception_unfactored_blocks': exception['unfactored_blocks'],
        'exception_small_source_chains_excluded': linear['complete_exceptional_chains_below10000_excluded'],
        'gap_finite_rows_replayed': gap['finite_source_rows'],
        'short_index_omega_upper': data['short_index_omega_upper'],
        'short_index_B_T_v11_upper': [13, 16, 23],
        'old_Nagell_exponent_two_used': True, 'new_Brauer_dependency': False,
        'entire_W1_excluded': False, 'entire_m2_excluded': False,
        'unknown_exponent_ceiling': None, 'mixed_index_truncation': None}


def main():
    data = read('research_round_20261024d_certificates.json')
    result = verify(data)
    negatives = 0
    for key, value in [('remaining_W1_shapes', []), ('entire_W1_excluded', True),
                       ('general_W1_bounds', {'omega_upper': 71, 'nonmixed_upper': 5}),
                       ('weighted_A_has_uniform_upper', True),
                       ('unknown_exponent_ceiling', 10000)]:
        bad = copy.deepcopy(data)
        bad[key] = value
        try:
            verify_claims(bad)
        except AssertionError:
            negatives += 1
        else:
            raise AssertionError('incomplete or overstated scope accepted')
    result['combination_negative_checks_passed'] = negatives
    result['source_sha256'] = data['source_sha256']
    (ROOT/'research_round_20261024d_verified.json').write_text(
        json.dumps(result, indent=2)+'\n', encoding='utf8')
    print(json.dumps({k: v for k, v in result.items() if k != 'source_sha256'}, indent=2))


if __name__ == '__main__':
    main()
