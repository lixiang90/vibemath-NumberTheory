"""Exact arithmetic for n21, H=B^v, R(A)=3PQ, total occupation two."""
from math import isqrt, prod
from pathlib import Path
import copy
import json
from verify_opn_branch_sieve import prime64
from research_round_20261024e_n21 import resultant

ROOT=Path(__file__).resolve().parent


def inverse(B,e):
    D=12*B**e-3;t=isqrt(D)
    if t*t!=D:return {'B':B,'e':e,'rule':'Q_discriminant_nonsquare','D':D,'root':t}
    Q=(t-1)//2
    if Q==85:return {'B':B,'e':e,'Q':Q,'rule':'Q_composite','factor':5}
    assert Q==127
    return {'B':B,'e':e,'Q':Q,'rule':'remaining_pair'}


def certificate():
    bs=[2437,2731,5419,6930379]
    return {'model':'nA21,H=B^v,R(A)=3PQ,Ctotal2',
            'B_candidates':bs,'inverse_cases':[inverse(b,e) for b in bs for e in (1,2)],
            'pure_R3_uniqueness_discriminants':[24,105],
            'remaining_pair':{'B':5419,'Q':127},
            'A_divides_constant':145543,'A_constant_prime':True,
            'remaining_A':145543,'low_layer_denominator':381,'R_A_remainder':3,
            'entire_double_ordinary_C2_case_excluded':True,
            'entire_nA21_excluded':False,'high_exponent_ceiling':None}


def verify(data):
    assert data['model']=='nA21,H=B^v,R(A)=3PQ,Ctotal2'
    bs=[2437,2731,5419,6930379]
    assert data['B_candidates']==bs and all(prime64(b) for b in bs)
    C=[1,-1,0,1,-1,0,1,0,-1,1,0,-1,1];G=[-26,3,6,7,6,3,1]
    assert resultant(C,G)==prod(bs)
    assert data['pure_R3_uniqueness_discriminants']==[24,105]
    assert all(isqrt(d)**2<d<(isqrt(d)+1)**2 for d in (24,105))
    assert [(r['B'],r['e']) for r in data['inverse_cases']]==[(b,e) for b in bs for e in (1,2)]
    remaining=[]
    for row in data['inverse_cases']:
        B,e=row['B'],row['e'];D=12*B**e-3;t=isqrt(D)
        if row['rule']=='Q_discriminant_nonsquare':
            assert row['D']==D and row['root']==t and t*t<D<(t+1)**2
            continue
        assert t*t==D;Q=(t-1)//2;assert row['Q']==Q
        if row['rule']=='Q_composite':assert 1<row['factor']<Q and Q%row['factor']==0
        else:
            assert row['rule']=='remaining_pair' and prime64(Q);remaining.append((B,Q))
    assert remaining==[(5419,127)]
    assert data['remaining_pair']=={'B':5419,'Q':127}
    den=3*127;constant=den*den+den+1
    assert data['A_divides_constant']==constant==145543 and prime64(constant)
    assert data['A_constant_prime'] is True and data['remaining_A']==constant
    assert data['low_layer_denominator']==den==381
    assert data['R_A_remainder']==(constant*constant+constant+1)%den==3
    assert data['entire_double_ordinary_C2_case_excluded'] is True
    assert data['entire_nA21_excluded'] is False and data['high_exponent_ceiling'] is None
    return {'verified':True,'entire_double_ordinary_C2_case_excluded':True,
            'B_inverse_cases_checked':len(data['inverse_cases']),
            'last_A_constant':constant,'entire_nA21_excluded':False,
            'high_exponent_ceiling':None}


def main():
    data=certificate();result=verify(data);negative=0
    for key,value in [('inverse_cases',data['inverse_cases'][:-1]),
                      ('A_divides_constant',145544),('R_A_remainder',0),
                      ('entire_nA21_excluded',True)]:
        bad=copy.deepcopy(data);bad[key]=value
        try:verify(bad)
        except AssertionError:negative+=1
        else:raise AssertionError('bad C2 certificate accepted')
    result['negative_checks_passed']=negative
    (ROOT/'research_round_20261024e_n21_pureH_C2.json').write_text(json.dumps(data,indent=2)+'\n')
    (ROOT/'research_round_20261024e_n21_pureH_C2_verified.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
