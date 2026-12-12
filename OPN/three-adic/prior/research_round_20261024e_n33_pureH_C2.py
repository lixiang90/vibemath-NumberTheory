"""Combined stdlib checker: n_A=33, Phi33(A)=B^v forces C_total>=3.
The embedded single-target certificate and the double-target certificate
cover all possibilities with C_total<=2. No Phi33 nonsquare theorem is used.
"""
from __future__ import annotations
import copy
import json
from math import isqrt
from pathlib import Path
from research_round_20261024e_n33 import add,mul
from research_round_20261024e_n33_pureH_single import verify as verify_single
from research_round_20261024e_n33_pureH_single import check_bezout,check_disc_rows,Hpoly,discrow
HERE=Path(__file__).resolve().parent
STEM='research_round_20261024e_n33_pureH_C2'


def build():
    single=json.loads((HERE/'research_round_20261024e_n33_pureH_single.json').read_text(encoding='utf8'))
    hj=json.loads((HERE/(STEM+'_HJ_seed.json')).read_text(encoding='utf8'))
    bs=sorted(int(p) for p in hj['constant_factors'] if int(p)>=73 and int(p)%3==1)
    return {
      'scope':'W1,n_A=33,Phi33(A)=B^v,A>=1000',
      'ordinary_low_support_cover':['one_P_i1','one_P_i2','two_PQ'],
      'single_ordinary':single,
      'double_ordinary':{'R_A':'3*P*Q','C_total':2,
          'pure_R3_uniqueness_discriminants':[24,105],
          'both_return_A_constant':26,'P_pure_A_constant':26,
          'HJ':hj,'B_candidates':bs,
          'inverse_discriminants':[discrow(b,e) for b in bs for e in (1,2)]},
      'pureH_C_total_minimum':3,'requires_Phi33_nonsquare':False,
      'entire_n33_excluded':False,'imposed_unknown_exponent_ceiling':None,
    }


def verify(data):
    assert data['scope']=='W1,n_A=33,Phi33(A)=B^v,A>=1000'
    assert data['ordinary_low_support_cover']==['one_P_i1','one_P_i2','two_PQ']
    single=verify_single(data['single_ordinary'])
    row=data['double_ordinary']
    assert row['R_A']=='3*P*Q' and row['C_total']==2
    assert row['pure_R3_uniqueness_discriminants']==[24,105]
    assert all(isqrt(d)**2<d<(isqrt(d)+1)**2 for d in (24,105))
    assert row['both_return_A_constant']==row['P_pure_A_constant']==3**3-1==26
    assert 26==2*13 and 13<73
    r=[1,1,1];j=add(mul(mul(r,r),r),[-27])
    fs=check_bezout(row['HJ'],Hpoly(),j)
    bs=sorted(p for p in fs if p>=73 and p%3==1)
    assert row['B_candidates']==bs==[463,20857,6410449,44195383]
    check_disc_rows(row['inverse_discriminants'],bs)
    assert data['pureH_C_total_minimum']==3
    assert data['requires_Phi33_nonsquare'] is False
    assert data['entire_n33_excluded'] is False
    assert data['imposed_unknown_exponent_ceiling'] is None
    return {'ok':True,'pureH_C_total_minimum':3,
            'single_ordinary_verified':single['pureH_singleordinary_C2_excluded'],
            'double_ordinary_verified':True,'double_B_candidates':4,
            'double_inverse_discriminants':8,'requires_Phi33_nonsquare':False,
            'entire_n33_excluded':False,'unknown_exponent_ceiling':None}


def negative_checks(data):
    out=[]
    for label,mut in [
      ('missing_low_support',lambda d:d['ordinary_low_support_cover'].pop()),
      ('missing_double_B',lambda d:d['double_ordinary']['B_candidates'].pop()),
      ('missing_double_e2',lambda d:d['double_ordinary']['inverse_discriminants'].pop()),
      ('fake_HJ',lambda d:d['double_ordinary']['HJ']['U'].__setitem__(0,0)),
      ('global_overclaim',lambda d:d.__setitem__('entire_n33_excluded',True)),
    ]:
        d=copy.deepcopy(data);mut(d)
        try:verify(d)
        except AssertionError:out.append(label)
        else:raise AssertionError(label)
    return out


if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--write',action='store_true');args=ap.parse_args()
    path=HERE/(STEM+'.json')
    if args.write:path.write_text(json.dumps(build(),indent=2)+'\n',encoding='utf8')
    d=json.loads(path.read_text(encoding='utf8'));ans=verify(d)
    ans['negative_checks']=negative_checks(d)
    print(json.dumps(ans,indent=2))
