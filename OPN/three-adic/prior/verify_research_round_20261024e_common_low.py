"""Independent common pure-low receiver cover for all three short indices.

Open H-factor branches are preserved. Only n21 has zero remaining low-layer
pairs in this certificate; n15/n33 are reduced to explicit finite pair lists.
"""
from math import isqrt
from pathlib import Path
from hashlib import sha256
import copy
import json

from verify_opn_branch_sieve import prime64
from verify_remaining_k4 import replay
from verify_research_round_20261024e_n21_low_cover import (
    ROOT,PREFIX,read,phi,verify_primes,verify_seed,verify_roles,replay_big)
from research_round_20261024e_n15 import verify as verify_middle5
from research_round_20261024e_n21 import verify as verify_middle7
from research_round_20261024e_n33 import verify as verify_middle11


def verify_pair(row,known):
    A,B,ell=row['A'],row['B'],row['ell'];proof=row['proof'];rule=proof['rule']
    assert ell in (5,7,11)
    H=(A**(2*ell)+A**ell+1)//phi(A)
    if rule=='open':
        assert proof=={'rule':'open'}
        return False
    if rule=='absent_sigma_factor':
        q=proof['q'];assert 7<=q<73 and q!=11 and prime64(q)
        assert sum(pow(A,j,q) for j in range(3*ell))%q==0;return True
    if rule=='middle_one_mod3_witness':
        q=proof['q'];assert prime64(q) and q%3==1 and pow(A,ell,q)==1 and A%q!=1;return True
    if rule=='forced_H_ordinary_rejected':
        q=proof['q'];assert q<2**64 and prime64(q) and H%q==0 and proof['ordinary_row']['p']==q
        assert replay(proof['ordinary_row'],{A,B},limit=2)[0];return True
    if rule=='prime_H_ordinary_rejected':
        assert H in known and proof['ordinary_row']['p']==H
        assert replay_big(proof['ordinary_row'],A,B,known);return True
    if rule=='H_three_distinct_factors':
        ps=proof['prime_witnesses'];assert len(ps)==2 and len(set(ps))==2
        assert all(p<2**64 and prime64(p) for p in ps)
        rem=H
        for p in ps:
            assert rem%p==0
            while rem%p==0:rem//=p
        assert rem==proof['remaining_cofactor'] and rem>1
        return True
    p,ep=proof['p'],proof.get('p_load',proof.get('valuation'))
    assert (p in known or (p<2**64 and prime64(p))) and H%p==0
    rem=H;vp=0
    while rem%p==0:rem//=p;vp+=1
    assert vp==ep
    if rule=='H_ordinary_valuation_overflow':assert ep>2;return True
    q,eq=proof['q'],proof['q_load'];assert ep in (1,2) and eq in (1,2)
    assert H==p**ep*q**eq and q!=p and q%p and q not in (A,B)
    rt=isqrt(rem);assert (q,eq)==((rt,2) if rt*rt==rem else (rem,1))
    if rule=='H_second_ordinary_scope_failure':assert q<73 or q%3!=1;return True
    assert rule=='H_two_forced_ordinary' and q>=73 and q%3==1
    loads={p:ep,q:eq};closed=False
    assert [s['source'] for s in proof['trace']] in ([p],[p,q])
    for step in proof['trace']:
        n=phi(step['source']);outs={}
        for r in {3,A,B,p,q}:
            e=0
            while n%r==0:n//=r;e+=1
            if e:
                outs[str(r)]=e
                if r in loads:loads[r]+=e
        assert step['outputs']==outs and step['remaining']==n
        if n>1 or max(loads.values())>2:closed=True;break
    assert closed and {int(p):e for p,e in proof['final_loads'].items()}==loads
    return True


def verify(data=None):
    r5=verify_middle5(json.loads((ROOT/'research_round_20261024e_n15.json').read_text()))
    r7=verify_middle7(json.loads((ROOT/'research_round_20261024e_n21.json').read_text()))
    r11=verify_middle11(json.loads((ROOT/'research_round_20261024e_n33.json').read_text()))
    assert r5['Phi5_has_no_1mod3_prime_target']
    assert r7['Phi7_has_no_one_mod3_prime_factor']
    assert r11['Phi11_has_no_1mod3_prime_divisor']
    extras=read('_prime_closures.json');known=verify_primes(extras['prime_nodes'])
    pool=verify_seed(read('_seed.json'),read('_factors.json'),known)
    roles=read('_roles.json');pairs=verify_roles(roles,pool)
    data=read('_final_pairs.json') if data is None else data
    assert data['entire_nA21_excluded'] is False and data['unknown_exponent_ceiling'] is None
    assert [r['ell'] for r in data['records']]==[ell for ell in (5,7,11) for _ in sorted(pairs)]
    results=[]
    for ell in (5,7,11):
        rows=[r for r in data['records'] if r['ell']==ell]
        assert [(r['A'],r['B'],r['i']) for r in rows]==sorted(pairs)
        opened=[{'A':r['A'],'B':r['B'],'i':r['i']}
                for r in rows if not verify_pair(r,known)]
        results.append({'ell':ell,'n_A':3*ell,'candidate_pairs_checked':len(rows),
                        'open_pairs':opened,'open_A':[r['A'] for r in opened],
                        'entire_pure_low_layer_excluded':not opened,
                        'entire_short_class_excluded':False})
    assert [len(r['open_pairs']) for r in results]==[7,0,5]
    return {'verified':True,'ordinary_start_rows':763,'complete_high_break_integers':923,
            'certified_receiver_pool_size':len(pool),'unfactored_receiver_blocks':0,
            'role_cases_checked':len(roles['records']),
            'middle_layer_no_1mod3_dependencies_reverified':[5,7,11],
            'rows':results,'entire_W1_excluded':False,'unknown_exponent_ceiling':None}


def main():
    result=verify();data=read('_final_pairs.json');checks={}
    for name,change in [
        ('missing_n15_pair',lambda d:d['records'].pop(0)),
        ('missing_n33_pair',lambda d:d['records'].pop()),
        ('false_open_closure',lambda d:next(r for r in d['records'] if r['proof']['rule']=='open')['proof'].update(rule='closed')),
        ('fake_exponent_ceiling',lambda d:d.update(unknown_exponent_ceiling=10000))]:
        bad=copy.deepcopy(data);change(bad)
        try:verify(bad)
        except (AssertionError,KeyError):checks[name]='rejected'
        else:raise AssertionError(name+' accepted')
    result['negative_checks_passed']=len(checks)
    (ROOT/'research_round_20261024e_common_low_verified.json').write_text(json.dumps(result,indent=2)+'\n')
    (ROOT/'research_round_20261024e_common_low_negative_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
