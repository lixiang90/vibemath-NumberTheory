"""Complete low-pure-B Ctotal2 replay for n_A=33.

Uses the complete common pool, but closes unknown-factor H branches by exact
leading congruences, rather than claiming their full factorization.
"""
from pathlib import Path
from math import isqrt
import json
import copy

from verify_research_round_20261024e_n21_low_cover import verify_primes,verify_seed,verify_roles
from verify_remaining_k4 import replay
from verify_opn_branch_sieve import prime64
from research_round_20261024e_n33 import verify as verify_middle
from research_round_20261024e_nonsquare import verify as verify_nonsquare

ROOT=Path(__file__).resolve().parent
PREFIX='research_round_20261024e_n21_low_cover'


def read(name):return json.loads((ROOT/name).read_text(encoding='utf8'))


def leading_survivors(A,B,cap=20):
    one=[];both=[]
    for b in range(cap+1):
        u=pow(B,b,A)
        if (1-3*u+3*u*u)%A==0:one.append(b)
        for d in range(b,cap-b+1):
            if b==d:continue
            v=pow(B,d,A)
            if (1-3*(u+v)+3*(u*u+u*v+v*v))%A==0:both.append([b,d])
    return one,both


def verify(data):
    assert data['scope']=='W1,nA33,R(A)=3B^i,C_total=2'
    middle=verify_middle(read('research_round_20261024e_n33.json'))
    assert middle['Phi11_has_no_1mod3_prime_divisor']
    assert verify_nonsquare(read('research_round_20261024e_nonsquare.json'))['Phi33_nonsquare_for_odd_A_ge1000']
    extra=read(PREFIX+'_prime_closures.json')
    known=verify_primes(extra['prime_nodes'])
    pool=verify_seed(read(PREFIX+'_seed.json'),read(PREFIX+'_factors.json'),known)
    pairs=verify_roles(read(PREFIX+'_roles.json'),pool)
    assert len(pairs)==147 and all(i==1 for A,B,i in pairs)
    assert [(r['A'],r['B'],r['i']) for r in data['rows']]==sorted(pairs)
    # Symbolic first-coefficient identity itself was independently checked in
    # the n15 module; the expression uses only H(0)=1,H'(0)=-1.
    from verify_research_round_20261024e_low_c2 import verify as verify_coefficient
    assert verify_coefficient(read('research_round_20261024e_low_c2.json'))['entire_low_pure_B_C2_excluded']
    assert data['H_initial_coefficients']==[1,-1]
    assert 4*1000**4>3**21
    # H with one ordinary target cannot be a square. The remaining H=P case
    # uses the same two-source argument as the n15 note, now H=-11A modB.
    def rmul(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]-a[1]*b[1])
    z=(-120,-132)
    e=rmul(rmul(z,z),z)
    assert (e[0]-27,e[1])==(2244645,570240)
    assert 4224**2-4224*16627+16627**2==7**2*37*73*1693
    assert data['single_ordinary_B_candidates']==[73,1693]
    for r in data['single_ordinary_inverse_cases']:
        B,i,D,k=(r[n] for n in ('B','i','discriminant','floor_sqrt'))
        assert D==12*B**i-3 and k*k<D<(k+1)**2
    assert [(r['B'],r['i']) for r in data['single_ordinary_inverse_cases']]==[(73,1),(73,2),(1693,1),(1693,2)]
    counts={}
    for r in data['rows']:
        A,B,i=r['A'],r['B'],r['i'];rule=r['rule'];counts[rule]=counts.get(rule,0)+1
        one,both=leading_survivors(A,B)
        assert r['one_leading_survivors']==one and r['both_leading_survivors']==both
        if rule=='leading_congruence':
            assert not one and not both
        elif rule=='absent_sigma_factor':
            q=r['q'];assert 7<=q<73 and q!=11 and prime64(q)
            assert sum(pow(A,j,q) for j in range(33))%q==0
        elif rule=='middle_one_mod3_witness':
            q=r['q'];assert prime64(q) and q%3==1 and pow(A,11,q)==1 and A%q!=1
        else:
            assert rule=='forced_H_ordinary_rejected'
            q=r['q'];H=(A**22+A**11+1)//(A*A+A+1)
            assert prime64(q) and H%q==0 and r['ordinary_row']['p']==q
            assert replay(r['ordinary_row'],{A,B},limit=2)[0]
    assert data['entire_low_pure_B_C2_excluded'] is True
    assert data['entire_nA33_excluded'] is False and data['unknown_exponent_ceiling'] is None
    return {'verified':True,'complete_receiver_pool_size':len(pool),'conditioned_pairs':len(pairs),
            'pair_closure_rules':counts,'single_ordinary_shape_excluded':True,
            'entire_low_pure_B_C2_excluded':True,'entire_nA33_excluded':False,
            'unknown_exponent_ceiling':None}


def main():
    data=read('research_round_20261024e_n33_low_C2.json');result=verify(data);neg=0
    for kind in ('missing_pair','fake_coefficient','missing_B_case','false_global'):
        bad=copy.deepcopy(data)
        if kind=='missing_pair':bad['rows'].pop()
        elif kind=='fake_coefficient':bad['rows'][0]['one_leading_survivors'].append(0)
        elif kind=='missing_B_case':bad['single_ordinary_inverse_cases'].pop()
        else:bad['entire_nA33_excluded']=True
        try:verify(bad)
        except AssertionError:neg+=1
        else:raise AssertionError('damaged low-C2 certificate accepted')
    result['negative_checks_passed']=neg
    (ROOT/'research_round_20261024e_n33_low_C2_verified.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
