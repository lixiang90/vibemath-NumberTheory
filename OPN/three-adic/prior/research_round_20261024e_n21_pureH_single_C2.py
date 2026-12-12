"""Independent n21 high-pure / single-low-ordinary C2 exclusion."""
from math import isqrt, prod
from pathlib import Path
import copy
import json
from verify_opn_branch_sieve import prime64
from research_round_20261024e_n21 import resultant
from research_round_20261024e_nonsquare import verify as verify_nonsquare,add,mul,scale

ROOT=Path(__file__).resolve().parent


def certificate():
    B=4488589281242376577
    return {'model':'nA21,H=B^v,R(A)=3P^i,Ctotal2',
            'nonsquare_dependency':'research_round_20261024e_nonsquare.json',
            'B_residue_mod8':1,
            'B_if_divides_RP':[2437,2731,5419,6930379],
            'forced_low_relations':['R(A)=3P','R(P)=3Q'],
            'Q_return_A_constant':17486,'Q_return_A_constant_factors':{'2':1,'7':1,'1249':1},
            'remaining_A':1249,'R_A_over3_factors':{'73':1,'7129':1},
            'K_coefficients':[1249,265,343,166,109,34,16,4,1],
            'K_resultant':20562810371943655312601990959646378107,
            'K_resultant_factors':{'127':1,'36071888637504133':1,'4488589281242376577':1},
            'only_B_mod8_one':B,
            'Q_inverse_cases':[{'e':e,'D':12*B**e-3,'root':isqrt(12*B**e-3)} for e in (1,2)],
            'entire_single_low_ordinary_C2_case_excluded':True,
            'entire_nA21_excluded':False,'high_exponent_ceiling':None}


def verify(data):
    assert data['model']=='nA21,H=B^v,R(A)=3P^i,Ctotal2'
    assert data['nonsquare_dependency']=='research_round_20261024e_nonsquare.json'
    dependency=verify_nonsquare(json.loads((ROOT/data['nonsquare_dependency']).read_text()))
    assert dependency['Phi21_nonsquare_for_odd_A_ge1000']
    assert dependency['pure_high_layer_Bv_implies_v_odd_and_B_1mod8']
    assert data['B_residue_mod8']==1
    C=[1,-1,0,1,-1,0,1,0,-1,1,0,-1,1];R=[1,1,1]
    F=add(add(mul(R,R),scale(R,3)),[9])
    G=add(mul(mul(R,R),R),[-27])
    bs=[2437,2731,5419,6930379]
    assert data['B_if_divides_RP']==bs and all(prime64(p) and p%8!=1 for p in bs)
    assert resultant(C,G)==prod(bs)
    assert data['forced_low_relations']==['R(A)=3P','R(P)=3Q']
    c=27**3-13**3
    assert data['Q_return_A_constant']==c==17486
    assert data['Q_return_A_constant_factors']=={'2':1,'7':1,'1249':1}
    assert c==2*7*1249 and prime64(1249)
    assert data['remaining_A']==1249 and data['R_A_over3_factors']=={'73':1,'7129':1}
    assert (1249**2+1249+1)==3*73*7129 and prime64(73) and prime64(7129)
    K=add(add(mul(F,F),scale(F,27)),[729])
    assert K==data['K_coefficients']
    fs={int(p):e for p,e in data['K_resultant_factors'].items()}
    assert fs=={127:1,36071888637504133:1,4488589281242376577:1}
    assert all(prime64(p) for p in fs)
    value=prod(p**e for p,e in fs.items())
    assert resultant(C,K)==data['K_resultant']==value==20562810371943655312601990959646378107
    B=data['only_B_mod8_one'];assert [p for p in fs if p%8==1]==[B]==[4488589281242376577]
    assert [r['e'] for r in data['Q_inverse_cases']]==[1,2]
    for row in data['Q_inverse_cases']:
        D=12*B**row['e']-3;t=isqrt(D)
        assert row['D']==D and row['root']==t and t*t<D<(t+1)**2
    assert data['entire_single_low_ordinary_C2_case_excluded'] is True
    assert data['entire_nA21_excluded'] is False and data['high_exponent_ceiling'] is None
    return {'verified':True,'entire_single_low_ordinary_C2_case_excluded':True,
            'integer_resultants_checked':2,'Q_inverse_cases_checked':2,
            'Runge_nonsquare_dependency_checked':True,
            'entire_nA21_excluded':False,'high_exponent_ceiling':None}


def main():
    data=certificate();result=verify(data);negative=0
    for key,value in [('B_residue_mod8',3),('Q_return_A_constant',1249),
                      ('Q_inverse_cases',data['Q_inverse_cases'][:1]),('entire_nA21_excluded',True)]:
        bad=copy.deepcopy(data);bad[key]=value
        try:verify(bad)
        except AssertionError:negative+=1
        else:raise AssertionError('bad single C2 certificate accepted')
    result['negative_checks_passed']=negative
    (ROOT/'research_round_20261024e_n21_pureH_single_C2.json').write_text(json.dumps(data,indent=2)+'\n')
    (ROOT/'research_round_20261024e_n21_pureH_single_C2_verified.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
