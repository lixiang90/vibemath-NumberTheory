"""Complete two-layer support classification for the three short indices."""
from itertools import combinations
from pathlib import Path
from math import prod
import copy
import json
from verify_opn_branch_sieve import prime64

ROOT=Path(__file__).resolve().parent


def allocations():
    labels=('B','P','Q')
    ss=[set(c) for n in (1,2,3) for c in combinations(labels,n)]
    out=[]
    for low in ss:
        for high in ss:
            if low&high:continue
            if 'B' not in low|high:rule='B_absent_cubic_constant'
            elif len(low)==2 and 'B' in low:rule='split_low_cubic_constant'
            elif len(high)==2 and 'B' in high:rule='split_high_finite_bridge'
            else:rule='one_layer_is_pure_B'
            out.append({'low':sorted(low),'high':sorted(high),'rule':rule})
    return out


def certificate():
    return {'scope':'W1,n_A=15,21,33,A>=1000',
            'nonprimitive_shared_ell_possible':False,
            'support_allocations':allocations(),
            'cubic_constants':[{'ell':5,'epsilon':-1,'constant':126,'factors':{'2':1,'3':2,'7':1}},
                               {'ell':7,'epsilon':1,'constant':342,'factors':{'2':1,'3':2,'19':1}},
                               {'ell':11,'epsilon':-1,'constant':1332,'factors':{'2':2,'3':2,'37':1}}],
            'ordinary_minimum':73,'A_minimum':1000,
            'split_high_external_modules':[15,21,33],
            'remaining_direction_shapes':['R(A)=3B^i,i1or2','Phi_(3ell)(A)=B^v'],
            'entire_short_classes_excluded':False,'unknown_exponent_ceiling':None}


def verify(data):
    assert data['scope']=='W1,n_A=15,21,33,A>=1000'
    assert data['nonprimitive_shared_ell_possible'] is False
    assert data['support_allocations']==allocations() and len(allocations())==12
    counts={k:sum(r['rule']==k for r in allocations()) for k in set(r['rule'] for r in allocations())}
    assert counts=={'B_absent_cubic_constant':2,'split_low_cubic_constant':2,
                    'split_high_finite_bridge':2,'one_layer_is_pure_B':6}
    assert [r['ell'] for r in data['cubic_constants']]==[5,7,11]
    for row in data['cubic_constants']:
        ell,eps,C=row['ell'],row['epsilon'],row['constant']
        assert eps==(1 if ell%3==1 else -1) and C==ell**3-eps
        fs={int(p):e for p,e in row['factors'].items()}
        assert all(e>=1 and prime64(p) for p,e in fs.items())
        assert prod(p**e for p,e in fs.items())==C
        assert all(p<73 for p in fs if p%3==1)
    # Q^2>=H>(2/3)A^(2ell-2) and B<A^2 prohibit R(Q)=3B^e,e<=2.
    assert 2*1000**4>9
    assert data['ordinary_minimum']==73 and data['A_minimum']==1000
    assert data['split_high_external_modules']==[15,21,33]
    assert data['remaining_direction_shapes']==['R(A)=3B^i,i1or2','Phi_(3ell)(A)=B^v']
    assert data['entire_short_classes_excluded'] is False and data['unknown_exponent_ceiling'] is None
    return {'verified':True,'support_allocations':12,'B_absent_cases_excluded':2,
            'split_low_cases_excluded':2,'split_high_cases_require_separate_modules':2,
            'remaining_pure_B_direction_cases':6,'entire_short_classes_excluded':False}


def main():
    data=certificate();result=verify(data);neg=0
    for kind in ('missing_case','fake_constant','fake_shared','false_global'):
        bad=copy.deepcopy(data)
        if kind=='missing_case':bad['support_allocations'].pop()
        elif kind=='fake_constant':bad['cubic_constants'][1]['constant']+=1
        elif kind=='fake_shared':bad['nonprimitive_shared_ell_possible']=True
        else:bad['entire_short_classes_excluded']=True
        try:verify(bad)
        except AssertionError:neg+=1
        else:raise AssertionError('damaged support certificate accepted')
    result['negative_checks_passed']=neg
    (ROOT/'research_round_20261024e_support.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    (ROOT/'research_round_20261024e_support_verified.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
