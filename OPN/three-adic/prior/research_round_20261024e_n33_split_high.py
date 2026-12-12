"""Exact finite check for the n_A=33 split-high support exclusion."""
from __future__ import annotations
import copy
import json
from math import isqrt,prod
from pathlib import Path
from research_round_20261024e_n33 import prime64,add,mul,scale,polyvalue,R
HERE=Path(__file__).resolve().parent
STEM='research_round_20261024e_n33_split_high'


def build():
    first=json.loads((HERE/'research_round_20261024e_n33.json').read_text(encoding='utf-8-sig'))
    q=44195383
    fs=[1759,370140595549]
    return {
      'model':{'A_min':1000,'R_A':'3*P^i','H_A':'B^v*Q^j','i':[1,2],
               'ordinary_exponent':2,'B_min':73},
      'HF':first['bezout']['HF'],
      'Q_candidates':[463,6410449,44195383],
      'case_463':{'absent_prime':19},
      'case_6410449':{'required_primes':[307,439],'P_strict_lower':577},
      'case_44195383':{
        'output_factors':{'3':1,'1759':1,'370140595549':1},
        'A_roles':[{'A':a,'H_mod_Q':polyvalue(first['bezout']['HF']['first'],a,q)} for a in fs],
        'P_roles':[{'P':p,'i':i,'discriminant':12*p**i-3,'floor_sqrt':isqrt(12*p**i-3)}
                   for p in fs for i in (1,2)]},
      'split_high_excluded':True,'entire_n33_excluded':False,
      'imposed_unknown_exponent_ceiling':None,
    }


def verify(data):
    assert data['model']=={'A_min':1000,'R_A':'3*P^i','H_A':'B^v*Q^j','i':[1,2],
                          'ordinary_exponent':2,'B_min':73}
    assert data['split_high_excluded'] is True
    assert data['entire_n33_excluded'] is False
    assert data['imposed_unknown_exponent_ceiling'] is None
    row=data['HF'];r=[1,1,1]
    h=[1,-1,0,1,-1,0,1,-1,0,1,-1,1,0,-1,1,0,-1,1,0,-1,1]
    f=add(add(mul(r,r),scale(r,3)),[9])
    assert row['first']==h and row['second']==f
    assert add(mul(row['U'],h),mul(row['V'],f))==[row['constant']]
    fs={int(p):e for p,e in row['constant_factors'].items()}
    assert prod(p**e for p,e in fs.items())==row['constant']
    assert all(prime64(p) and e>0 for p,e in fs.items())
    qs=sorted(p for p in fs if p>=73 and p%3==1)
    assert data['Q_candidates']==qs==[463,6410449,44195383]
    assert data['case_463']=={'absent_prime':19} and R(463)%19==0 and prime64(19)
    c=data['case_6410449']
    assert c=={'required_primes':[307,439],'P_strict_lower':577}
    assert (1000**2+1000+1)>3*577**2
    assert all(prime64(p) and R(6410449)%p==0 and p<577 and p%3==1 for p in (307,439))
    c=data['case_44195383'];q=44195383;ps=(1759,370140595549)
    assert c['output_factors']=={'3':1,'1759':1,'370140595549':1}
    assert R(q)==3*prod(ps) and all(prime64(p) and p%3==1 for p in ps)
    expected=[]
    for a in ps:
        z=polyvalue(h,a,q)
        assert z!=0
        expected.append({'A':a,'H_mod_Q':z})
    assert c['A_roles']==expected
    expected=[]
    for p in ps:
        for i in (1,2):
            d=12*p**i-3;s=isqrt(d)
            assert s*s<d<(s+1)**2
            expected.append({'P':p,'i':i,'discriminant':d,'floor_sqrt':s})
    assert c['P_roles']==expected
    return {'ok':True,'split_high_excluded':True,'entire_n33_excluded':False,
            'Q_candidates':3,'A_role_rejections':2,'P_role_rejections':4}


def negative_checks(data):
    out=[]
    for label,mut in [('missing_P_i2',lambda d:d['case_44195383']['P_roles'].pop()),
                      ('missing_second_output',lambda d:d['case_6410449']['required_primes'].pop())]:
        d=copy.deepcopy(data);mut(d)
        try:verify(d)
        except AssertionError:out.append(label)
        else:raise AssertionError(label)
    return out


if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--write',action='store_true');args=ap.parse_args()
    path=HERE/(STEM+'.json')
    if args.write:path.write_text(json.dumps(build(),indent=2)+'\n',encoding='utf-8')
    data=json.loads(path.read_text(encoding='utf-8-sig'))
    ans=verify(data);ans['negative_checks']=negative_checks(data)
    print(json.dumps(ans,indent=2))
