"""Stdlib proof certificate: n_A=33, pure Phi33 high layer,
one ordinary Phi3 target and C_total=2 are incompatible.
No Phi33 nonsquare/perfect-power theorem or unknown exponent bound is used.
"""
from __future__ import annotations
import copy
import json
from math import isqrt,prod
from pathlib import Path
from research_round_20261024e_n33 import prime64,add,mul,scale,polyvalue,R
HERE=Path(__file__).resolve().parent
STEM='research_round_20261024e_n33_pureH_single'


def Hpoly():return [1,-1,0,1,-1,0,1,-1,0,1,-1,1,0,-1,1,0,-1,1,0,-1,1]


def valuation(n,p):
    k=0
    while n%p==0:n//=p;k+=1
    return k


def discrow(B,e):
    d=12*B**e-3
    return {'B':B,'e':e,'discriminant':d,'floor_sqrt':isqrt(d)}


def build():
    first=json.loads((HERE/'research_round_20261024e_n33.json').read_text(encoding='utf-8-sig'))
    hk=json.loads((HERE/(STEM+'_HK_seed.json')).read_text(encoding='utf8'))
    fs={463:{'307':1,'509569':1},
        6410449:{'15667':1,'1912135287691':1},
        44195383:{'379':1,'439':1,'3266269':1,'2620147':1}}
    rows=[]
    for B in (463,6410449,44195383):
        n=(27*B)**2+13*27*B+169
        aa=sorted(int(p) for p in fs[B] if int(p)>=1000 and int(p)%3==1)
        rows.append({'B':B,'HF_constant_valuation':1,'b_forced':1,
                     'A_norm':n,'A_norm_factors':fs[B],
                     'A_closures':[{'A':a,'H_mod_B':polyvalue(Hpoly(),a,B)} for a in aa]})
    hkbs=sorted(int(p) for p in hk['constant_factors'] if int(p)>=73 and int(p)%3==1)
    return {
      'scope':'W1,n_A=33,R(A)=3*P^i,Phi33(A)=B^v,C_total=2',
      'A_min':1000,'low_exponents':[1,2],
      'support_cases':['P_pure_B','P_mixed_BQ','P_pure_Q'],
      'HF':first['bezout']['HF'],'HK':hk,
      'pure_P_B_discriminants':[discrow(b,e) for b in (463,6410449,44195383) for e in (1,2)],
      'mixed_BQ_cases':rows,
      'mixed_Q_pure_B_discriminants':[discrow(b,e) for b in (463,6410449,44195383) for e in (1,2)],
      'pure_Q_A_norm':1249,'pure_Q_A_closure':{'A':1249,'P_factor':73,'P_cofactor':7129},
      'pure_Q_B_candidates':hkbs,
      'pure_Q_B_discriminants':[discrow(b,e) for b in hkbs for e in (1,2)],
      'pureH_singleordinary_C2_excluded':True,
      'requires_Phi33_nonsquare':False,'entire_n33_excluded':False,
      'imposed_unknown_exponent_ceiling':None,
      'dependencies':['ordinary input capacities','A>=1000','Nagell R(x)=3y^e implies e<=2'],
    }


def check_disc_rows(rows,bs):
    expected=[discrow(b,e) for b in bs for e in (1,2)]
    assert rows==expected
    for row in rows:
        d=row['discriminant'];z=row['floor_sqrt']
        assert z*z<d<(z+1)**2


def check_bezout(row,a,b):
    assert row['first']==a and row['second']==b
    assert add(mul(row['U'],a),mul(row['V'],b))==[row['constant']]
    fs={int(p):e for p,e in row['constant_factors'].items()}
    assert all(prime64(p) and e>=1 for p,e in fs.items())
    assert prod(p**e for p,e in fs.items())==row['constant']
    return fs


def verify(data):
    assert data['scope']=='W1,n_A=33,R(A)=3*P^i,Phi33(A)=B^v,C_total=2'
    assert data['A_min']==1000 and data['low_exponents']==[1,2]
    assert data['support_cases']==['P_pure_B','P_mixed_BQ','P_pure_Q']
    assert data['pureH_singleordinary_C2_excluded'] is True
    assert data['requires_Phi33_nonsquare'] is False
    assert data['entire_n33_excluded'] is False
    assert data['imposed_unknown_exponent_ceiling'] is None
    h=Hpoly();r=[1,1,1]
    target=[0]*23;target[0]=target[11]=target[22]=1
    assert mul(h,r)==target
    f=add(add(mul(r,r),scale(r,3)),[9])
    k=add(add(mul(f,f),scale(f,27)),[729])
    hffs=check_bezout(data['HF'],h,f)
    hkfs=check_bezout(data['HK'],h,k)
    hfbs=sorted(p for p in hffs if p>=73 and p%3==1)
    assert hfbs==[463,6410449,44195383]
    check_disc_rows(data['pure_P_B_discriminants'],hfbs)
    check_disc_rows(data['mixed_Q_pure_B_discriminants'],hfbs)
    rows=data['mixed_BQ_cases']
    assert [row['B'] for row in rows]==hfbs
    total=0
    for row in rows:
        B=row['B']
        assert row['HF_constant_valuation']==valuation(data['HF']['constant'],B)==1
        # H>B for A>=1000 gives v>1.  The Bezout identity then forces b=1.
        assert 999*1000**19>B
        assert row['b_forced']==1
        n=(27*B)**2+13*27*B+169
        assert row['A_norm']==n
        fs={int(p):e for p,e in row['A_norm_factors'].items()}
        assert all(prime64(p) and e>=1 for p,e in fs.items())
        assert prod(p**e for p,e in fs.items())==n
        aa=sorted(p for p in fs if p>=1000 and p%3==1)
        expected=[]
        for a in aa:
            z=polyvalue(h,a,B)
            assert z!=0
            expected.append({'A':a,'H_mod_B':z})
        assert row['A_closures']==expected
        total+=len(aa)
    assert data['pure_Q_A_norm']==13**2+13*27+27**2==1249
    assert prime64(1249)
    assert data['pure_Q_A_closure']=={'A':1249,'P_factor':73,'P_cofactor':7129}
    assert R(1249)==3*73*7129 and 1<73<R(1249)//3
    hkbs=sorted(p for p in hkfs if p>=73 and p%3==1)
    assert hkbs==data['pure_Q_B_candidates']
    assert len(hkbs)==6
    check_disc_rows(data['pure_Q_B_discriminants'],hkbs)
    return {'ok':True,'pureH_singleordinary_C2_excluded':True,
            'requires_Phi33_nonsquare':False,'HF_mixed_B_cases':len(rows),
            'mixed_A_closures':total,'HK_pure_B_candidates':len(hkbs),
            'pure_B_inverse_discriminants':24,'entire_n33_excluded':False,
            'unknown_exponent_ceiling':None}


def negative_checks(data):
    out=[]
    for label,mut in [
        ('missing_mixed_B',lambda d:d['mixed_BQ_cases'].pop()),
        ('missing_mixed_A',lambda d:d['mixed_BQ_cases'][1]['A_closures'].pop()),
        ('missing_Q_inverse_e2',lambda d:d['pure_Q_B_discriminants'].pop()),
        ('fake_vB1',lambda d:d['mixed_BQ_cases'][0].__setitem__('HF_constant_valuation',2)),
        ('whole_n33_overclaim',lambda d:d.__setitem__('entire_n33_excluded',True)),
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
    d=json.loads(path.read_text(encoding='utf8'))
    ans=verify(d);ans['negative_checks']=negative_checks(d)
    print(json.dumps(ans,indent=2))
