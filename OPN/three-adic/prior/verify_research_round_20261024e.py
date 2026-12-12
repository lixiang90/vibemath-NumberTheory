"""Round-e coordinator: exact scope, all C=2 exclusions, and remaining pairs."""
from pathlib import Path
from hashlib import sha256
import json
import copy

from verify_research_round_20261024d import verify as verify_prior
from research_round_20261024e_n15 import verify as verify15
from research_round_20261024e_n15_pureH import verify as verify15H
from verify_research_round_20261024e_low_c2 import verify as verify15L
from research_round_20261024e_n21 import verify as verify21
from research_round_20261024e_n21_split import verify as verify21split
from research_round_20261024e_n21_pureH_C2 import verify as verify21Hd
from research_round_20261024e_n21_pureH_single_C2 import verify as verify21Hs
from research_round_20261024e_n33 import verify as verify33
from research_round_20261024e_n33_split_high import verify as verify33split
from research_round_20261024e_n33_pureH_C2 import verify as verify33H
from verify_research_round_20261024e_n33_low_C2 import verify as verify33L
from research_round_20261024e_support import verify as verify_support
from research_round_20261024e_nonsquare import verify as verify_nonsquare
from research_round_20261024e_profiles import verify as verify_profiles
from research_round_20261024e_growth import verify as verify_growth
from verify_research_round_20261024e_common_low import verify as verify_common_low

ROOT=Path(__file__).resolve().parent
CERTIFICATES=(
 'research_round_20261024d_certificates.json',
 'research_round_20261024e_n15.json','research_round_20261024e_n15_pureH.json',
 'research_round_20261024e_low_c2.json',
 'research_round_20261024e_n21.json','research_round_20261024e_n21_split.json',
 'research_round_20261024e_n21_pureH_C2.json','research_round_20261024e_n21_pureH_single_C2.json',
 'research_round_20261024e_n33.json','research_round_20261024e_n33_split_high.json',
 'research_round_20261024e_n33_pureH_C2.json','research_round_20261024e_n33_low_C2.json',
 'research_round_20261024e_support.json','research_round_20261024e_nonsquare.json',
 'research_round_20261024e_profiles.json','research_round_20261024e_growth.json',
 'research_round_20261024e_n21_low_cover_seed.json','research_round_20261024e_n21_low_cover_factors.json',
 'research_round_20261024e_n21_low_cover_roles.json','research_round_20261024e_n21_low_cover_prime_closures.json',
 'research_round_20261024e_n21_low_cover_final_pairs.json')
CHECKERS=(
 'verify_research_round_20261024e.py','research_round_20261024e_n15.py',
 'research_round_20261024e_n15_pureH.py','verify_research_round_20261024e_low_c2.py',
 'research_round_20261024e_n21.py','research_round_20261024e_n21_split.py',
 'research_round_20261024e_n21_pureH_C2.py','research_round_20261024e_n21_pureH_single_C2.py',
 'research_round_20261024e_n33.py','research_round_20261024e_n33_split_high.py',
 'research_round_20261024e_n33_pureH_C2.py','research_round_20261024e_n33_pureH_single.py',
 'verify_research_round_20261024e_n33_low_C2.py','research_round_20261024e_support.py',
 'research_round_20261024e_nonsquare.py','research_round_20261024e_profiles.py',
 'research_round_20261024e_growth.py','verify_research_round_20261024e_common_low.py',
 'verify_research_round_20261024e_n21_low_cover.py')


def read(name):return json.loads((ROOT/name).read_text(encoding='utf8'))


def check_claims(data):
    assert data['model']=='t=4,q^alpha=5,K=5,m=2,W=1'
    assert data['short_indices']==[15,21,33]
    assert data['occupation_lower']==[3,3,3]
    assert data['omega_upper']==[24,30,42]
    assert data['nonmixed_ordinary_upper']==[5,5,5]
    assert data['middle_layers_have_only_2mod3_prime_divisors'] is True
    assert data['ordinary_2mod3_targets_preserved'] is True
    assert data['minimum_high_upper_exclusive']==44073830592963433663746122
    assert data['smaller_high_Phi5_unit_upper']==25
    assert data['open_low_pure_A']=={
      '15':[2677,5347,5839,16453,51787,1187383,3785251],
      '21':[], '33':[13999,51787,68743,698419,2792809]}
    assert data['entire_low_pure_n21_excluded'] is True
    assert data['entire_short_class_excluded']==[False,False,False]
    assert data['entire_W1_excluded'] is False and data['global_OPN_nonexistence_proved'] is False
    assert data['unknown_exponent_ceiling'] is None and data['mixed_tail_truncation'] is None


def verify(data):
    check_claims(data)
    assert set(data['source_sha256'])==set(CERTIFICATES+CHECKERS)
    for name,digest in data['source_sha256'].items():
        assert sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    prior=verify_prior(read(CERTIFICATES[0]));assert prior['general_W1_bounds']['nonmixed_upper']==6
    n15=verify15(read(CERTIFICATES[1]));h15=verify15H(read(CERTIFICATES[2]));l15=verify15L(read(CERTIFICATES[3]))
    assert n15['Phi5_has_no_1mod3_prime_target'] and n15['Phi5_ordinary_2mod3_targets_preserved']
    assert h15['entire_pureH_Ctotal2_excluded'] and l15['entire_low_pure_B_C2_excluded']
    n21=verify21(read(CERTIFICATES[4]));s21=verify21split(read(CERTIFICATES[5]))
    hd21=verify21Hd(read(CERTIFICATES[6]));hs21=verify21Hs(read(CERTIFICATES[7]))
    assert n21['Phi7_has_no_one_mod3_prime_factor'] and s21['both_B_mixed_layers_excluded']
    assert hd21['entire_double_ordinary_C2_case_excluded'] and hs21['entire_single_low_ordinary_C2_case_excluded']
    n33=verify33(read(CERTIFICATES[8]));s33=verify33split(read(CERTIFICATES[9]))
    h33=verify33H(read(CERTIFICATES[10]));l33=verify33L(read(CERTIFICATES[11]))
    assert n33['Phi11_has_no_1mod3_prime_divisor'] and s33['split_high_excluded']
    assert h33['pureH_C_total_minimum']==3 and l33['entire_low_pure_B_C2_excluded']
    support=verify_support(read(CERTIFICATES[12]));assert support['support_allocations']==12
    nonsquare=verify_nonsquare(read(CERTIFICATES[13]));assert nonsquare['Phi33_nonsquare_for_odd_A_ge1000']
    profiles=verify_profiles(read(CERTIFICATES[14]));growth=verify_growth(read(CERTIFICATES[15]))
    common=verify_common_low(read(CERTIFICATES[20]))
    assert common['unfactored_receiver_blocks']==0 and common['certified_receiver_pool_size']==937
    assert {str(r['n_A']):r['open_A'] for r in common['rows']}==data['open_low_pure_A']
    assert profiles['omega_upper']==data['omega_upper']
    assert growth['minimum_high_upper_exclusive']==data['minimum_high_upper_exclusive']
    assert growth['smaller_high_Phi5_unit_upper']==25
    for ell,r in zip((5,7,11),data['omega_upper']):
        assert 6+2+(4-3)+(3*ell-1)+1==r==3*ell+9
    return {'verified':True,'model':data['model'],'short_indices':[15,21,33],
            'occupation_lower':[3,3,3],'omega_upper':[24,30,42],
            'nonmixed_ordinary_upper':[5,5,5],
            'middle_layers_have_only_2mod3_prime_divisors':True,
            'pure_low_receiver_pool':937,'pure_low_role_cases':common['role_cases_checked'],
            'pure_low_pair_checks_per_class':147,'open_low_pure_A':data['open_low_pure_A'],
            'entire_low_pure_n21_excluded':True,
            'minimum_high_upper_exclusive':data['minimum_high_upper_exclusive'],
            'minimum_high_upper_binary_bits':86,'smaller_high_Phi5_unit_upper':25,
            'B_active_order5_index_v11_upper':profiles['B_active_order5_index_v11_upper'],
            'entire_short_class_excluded':[False,False,False],'entire_W1_excluded':False,
            'unknown_exponent_ceiling':None,'mixed_tail_truncation':None}


def main():
    data=read('research_round_20261024e_certificates.json');result=verify(data);neg=0
    for key,value in [('occupation_lower',[4,3,3]),('omega_upper',[23,30,42]),
                      ('ordinary_2mod3_targets_preserved',False),
                      ('entire_short_class_excluded',[False,True,False]),
                      ('unknown_exponent_ceiling',10000)]:
        bad=copy.deepcopy(data);bad[key]=value
        try:check_claims(bad)
        except AssertionError:neg+=1
        else:raise AssertionError('overstated short-index result accepted')
    result['combination_negative_checks_passed']=neg
    result['source_sha256']=data['source_sha256']
    (ROOT/'research_round_20261024e_verified.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps({k:v for k,v in result.items() if k!='source_sha256'},indent=2))


if __name__=='__main__':main()
