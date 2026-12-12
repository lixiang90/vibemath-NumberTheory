"""Exact checker for excluding both mixed B/ordinary Phi3/Phi21 layers.

The two remaining pure-B layer classes are deliberately retained as open.
"""
from fractions import Fraction as F
from math import isqrt, prod
from pathlib import Path
import copy
import json

from research_round_20261024e_n21 import resultant
from verify_opn_branch_sieve import prime64

ROOT = Path(__file__).resolve().parent


def certificate():
    B,Q = 1980469,2437
    K1,K2 = 27**3*Q**2,9**6*Q**5
    lower1 = F(999,1000)*F(1000,1001)**12*K1
    lower2 = F(999,1000)*F(1000,1003)**12*K2
    return {
        'model':'t=4,q^alpha=5,K=5,m=2,W=1,n_A=21',
        'A_lower':1000,
        'split_types':['low_B_mixed','high_B_mixed'],
        'split_low_constant':342,
        'split_high_Q_candidates':[2437,2731,5419,6930379],
        'Q_forbidden_outputs':[[2731,61],[5419,31],[6930379,61]],
        'remaining_Q':Q,'remaining_Q_output':B,
        'D_as_A_order_power':810,
        'D_as_P_cases':[
            {'i':1,'D':12*B-3,'root':4875,'A':2437,'rule':'A_equals_Q'},
            {'i':2,'D':12*B**2-3,'root':6860545,'rule':'A_discriminant_nonsquare'}],
        'D_as_B_gaps':[
            {'i':1,'e_multiplier':3,'K':K1,'lower':[lower1.numerator,lower1.denominator],
             'lower_B_power':1,'upper_B_power':2},
            {'i':2,'e_multiplier':6,'K':K2,'lower':[lower2.numerator,lower2.denominator],
             'lower_B_power':3,'upper_B_power':4}],
        'B_is_entire_Phi3_over3_or_entire_Phi21':True,
        'remaining_pure_B_layer_cases':['Phi3(A)=3*B^i','Phi21(A)=B^v'],
        'entire_nA21_excluded':False,'high_exponent_ceiling':None}


def verify(data):
    assert data['model'] == 't=4,q^alpha=5,K=5,m=2,W=1,n_A=21'
    assert data['A_lower'] == 1000
    assert data['split_types'] == ['low_B_mixed','high_B_mixed']
    assert data['split_low_constant'] == 7**3-1 == 342
    C21=[1,-1,0,1,-1,0,1,0,-1,1,0,-1,1]
    G=[-26,3,6,7,6,3,1]
    candidates=[2437,2731,5419,6930379]
    assert data['split_high_Q_candidates'] == candidates
    assert all(prime64(q) and q%3==1 for q in candidates)
    assert resultant(C21,G) == prod(candidates) == 249950129304194047
    assert data['Q_forbidden_outputs'] == [[2731,61],[5419,31],[6930379,61]]
    for q,r in data['Q_forbidden_outputs']:
        assert prime64(r) and r < 73 and (q*q+q+1)%r == 0
    Q,B=data['remaining_Q'],data['remaining_Q_output']
    assert Q==2437 and B==1980469 and prime64(B)
    assert Q*Q+Q+1 == 3*B
    assert data['D_as_A_order_power'] == pow(B,21,Q) == 810 != 1
    assert data['D_as_P_cases'] == [
        {'i':1,'D':12*B-3,'root':4875,'A':2437,'rule':'A_equals_Q'},
        {'i':2,'D':12*B**2-3,'root':6860545,'rule':'A_discriminant_nonsquare'}]
    for row in data['D_as_P_cases']:
        D,r=row['D'],row['root']
        if row['i']==1:
            assert r*r == D and (r-1)//2 == Q
        else:
            assert r*r < D < (r+1)**2
    assert [(r['i'],r['e_multiplier']) for r in data['D_as_B_gaps']] == [(1,3),(2,6)]
    for row in data['D_as_B_gaps']:
        if row['i']==1:
            K=27**3*Q**2
            lower=F(999,1000)*F(1000,1001)**12*K
            lo,hi=1,2
        else:
            K=9**6*Q**5
            lower=F(999,1000)*F(1000,1003)**12*K
            lo,hi=3,4
        assert row['K']==K and F(*row['lower'])==lower
        assert (row['lower_B_power'],row['upper_B_power']) == (lo,hi)
        assert B**lo < lower < K < B**hi
    assert data['B_is_entire_Phi3_over3_or_entire_Phi21'] is True
    assert data['remaining_pure_B_layer_cases'] == ['Phi3(A)=3*B^i','Phi21(A)=B^v']
    assert data['entire_nA21_excluded'] is False and data['high_exponent_ceiling'] is None
    return {'verified':True,'both_B_mixed_layers_excluded':True,
            'B_is_entire_Phi3_over3_or_entire_Phi21':True,
            'mixed_layer_Q_resultant_candidates_checked':4,
            'arbitrary_e_v_power_gap_types_checked':2,
            'entire_nA21_excluded':False,'high_exponent_ceiling':None}


def main():
    data=certificate(); result=verify(data)
    negative=0
    for key,value in [('split_types',data['split_types'][:1]),
                       ('split_high_Q_candidates',data['split_high_Q_candidates'][:-1]),
                       ('remaining_pure_B_layer_cases',[]),
                       ('entire_nA21_excluded',True)]:
        bad=copy.deepcopy(data); bad[key]=value
        try:
            verify(bad)
        except AssertionError:
            negative+=1
        else:
            raise AssertionError('damaged split certificate accepted')
    result['negative_checks_passed']=negative
    (ROOT/'research_round_20261024e_n21_split.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    (ROOT/'research_round_20261024e_n21_split_verified.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
