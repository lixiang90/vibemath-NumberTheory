"""Exact local profiles with unbounded non-Euler high-component count K.

These are deficient integers, not odd perfect numbers. They balance selected
small-prime valuations and demonstrate why those local tests alone do not bound
K. The general infinite construction is proved in the accompanying note.
"""
from fractions import Fraction as F
from math import prod,gcd
from pathlib import Path
import copy
import json

from verify_opn_branch_sieve import prime64

ROOT=Path(__file__).resolve().parent


def valuation(n,p):
    e=0
    while n%p==0:n//=p;e+=1
    return e


def sigma(p,a):return (p**(a+1)-1)//(p-1)


def progression_primes(residue,modulus,lower,count,excluded=()):
    out=[];p=residue+max(0,(lower+1-residue+modulus-1)//modulus)*modulus
    excluded=set(excluded)
    while len(out)<count:
        if p not in excluded and prime64(p):out.append(p)
        p+=modulus
    return out


def make_profile(K):
    assert K>=4 and K%50==4
    L=100*(K+1)
    A=progression_primes(367,1815,L,1)[0]
    twos=progression_primes(1577,1815,L,K-3)
    ordinary=progression_primes(1,3,L,3,{A,*twos})
    return {'K':K,'base_threshold':L,'high_one_mod3':A,
            'high_two_mod3':twos,'ordinary_one_mod3':ordinary,
            'core':[[3,4],[5,1],[11,K]],
            'all_added_high_exponents':4,'all_ordinary_exponents':2,
            'asserted_OPN':False}


def certificate():
    absent=[p for p in range(7,74) if p!=11 and prime64(p)]
    def crt(residue,modulus):
        for q in absent:
            residue += ((-1-residue)*pow(modulus,-1,q)%q)*modulus
            modulus *= q
        return [residue,modulus]
    return {'scope':'local Euler-form deficient profiles; no full sigma closure',
            'K_family':'K=50*j+4,j>=0',
            'high_source_modulus':1815,'high_source_residues':[367,1577],
            'balanced_primes':[2,3,5,11],
            'v3_N':4,'Euler_component':[5,1],
            'shared_primitive_target':11,'shared_order':5,
            'uniform_abundance_upper':[133100,66825],
            'explicit_missing_sigma_target':3221,
            'stronger_small_absence_extension':{
                'absent_primes':absent,'parameter_L_example':101,
                'K_example':504,'high_one_CRT':crt(367,1815),
                'high_two_CRT':crt(1577,1815),
                'ordinary_residue':1,'ordinary_modulus':3*prod(absent),
                'actual_large_primes_enumerated':False},
            'profiles':[make_profile(K) for K in (4,54,104)],
            'proves_OPN_with_unbounded_K':False,
            'proves_selected_local_conditions_do_not_bound_K':True}


def verify_profile(row):
    K,L,A=row['K'],row['base_threshold'],row['high_one_mod3']
    assert K>=4 and K%50==4 and L==100*(K+1)
    assert row['core']==[[3,4],[5,1],[11,K]]
    assert row['all_added_high_exponents']==4 and row['all_ordinary_exponents']==2
    twos,ordinary=row['high_two_mod3'],row['ordinary_one_mod3']
    assert len(twos)==K-3 and len(ordinary)==3
    assert A%1815==367 and all(p%1815==1577 for p in twos)
    assert all(p%3==1 for p in ordinary)
    added=[A,*twos,*ordinary]
    assert len(added)==K+1 and len(set(added))==len(added)
    assert all(p>L and p<2**64 and prime64(p) for p in added)
    assert all(p not in (3,5,11) for p in added)
    factors=[(3,4),(5,1),(11,K),(A,4),*((p,4) for p in twos),*((p,2) for p in ordinary)]
    assert len({p for p,a in factors})==len(factors)
    actual_K=sum(p!=5 and a>2 for p,a in factors)
    assert actual_K==K and all(a%2==0 for p,a in factors if p!=5)
    assert 5%4==1 and 1%4==1
    sigmas=[sigma(p,a) for p,a in factors]
    balanced={}
    for q in (2,3,5,11):
        left=sum(valuation(s,q) for s in sigmas)
        right=int(q==2)+sum(a for p,a in factors if p==q)
        assert left==right
        balanced[str(q)]=left
    # Primitive output11 has exact order5 and one unit in every added high.
    for p in [A,*twos]:
        assert p%121==4 and p%5==2
        assert pow(p,5,11)==1 and p%11!=1
        assert valuation(sigma(p,4),11)==1
    assert sum(valuation(sigma(p,4),11) for p in [A,*twos])==K-2
    assert sigma(3,4)==11**2 and valuation(K+1,5)==1
    assert prime64(3221) and 3221 not in {p for p,a in factors}
    assert sigma(11,K)%3221==0
    # The 3-adic unit also agrees, not just its valuation.
    modulus=3**5
    Nmod=prod(pow(p,a,modulus) for p,a in factors)%modulus
    Smod=prod(s%modulus for s in sigmas)%modulus
    assert (Smod-2*Nmod)%modulus==0
    h=prod(F(s,p**a) for (p,a),s in zip(factors,sigmas))
    mass=sum(F(1,p) for p in added)
    assert mass<F(1,100)
    assert h<F(1331,675)/(1-mass)<F(133100,66825)<2
    assert row['asserted_OPN'] is False
    return {'K':K,'distinct_prime_count':len(factors),'matching_valuations':balanced,
            'shared_order5_sources':K-2,'abundance_decimal':float(h),
            'explicit_sigma_target_absent_from_N':3221,
            'deficient':True,'sigma_equals_2N':False}


def verify(data):
    assert data['scope']=='local Euler-form deficient profiles; no full sigma closure'
    assert data['K_family']=='K=50*j+4,j>=0'
    assert data['high_source_modulus']==15*121==1815
    assert data['high_source_residues']==[367,1577]
    for r in data['high_source_residues']:
        assert r%121==4 and r%5==2
    assert 367%3==1 and 1577%3==2
    assert data['balanced_primes']==[2,3,5,11]
    assert data['v3_N']==4 and data['Euler_component']==[5,1]
    assert data['shared_primitive_target']==11 and data['shared_order']==5
    assert data['uniform_abundance_upper']==[133100,66825]
    assert data['explicit_missing_sigma_target']==3221
    assert F(133100,66825)==F(1331,675)*F(100,99)<2
    assert [r['K'] for r in data['profiles']]==[4,54,104]
    results=[verify_profile(r) for r in data['profiles']]
    ext=data['stronger_small_absence_extension']
    absent=[p for p in range(7,74) if p!=11 and prime64(p)]
    assert ext['absent_primes']==absent
    L=ext['parameter_L_example']
    assert L==101 and prime64(L) and L>73 and L%10==1
    assert ext['K_example']==5*L-1==504
    for key,initial in [('high_one_CRT',367),('high_two_CRT',1577)]:
        residue,modulus=ext[key]
        assert modulus==1815*prod(absent) and gcd(residue,modulus)==1
        assert residue%1815==initial and all(residue%q==q-1 for q in absent)
        assert all(sum(pow(residue,j,q) for j in range(5))%q==1 for q in absent)
    assert ext['ordinary_residue']==1 and ext['ordinary_modulus']==3*prod(absent)
    assert ext['actual_large_primes_enumerated'] is False
    assert all((pow(11,5*L,q)-1)%q!=0 for q in absent)
    assert sigma(11,4)==5*3221 and prime64(3221)
    assert data['proves_OPN_with_unbounded_K'] is False
    assert data['proves_selected_local_conditions_do_not_bound_K'] is True
    return {'verified':True,'profiles':results,
            'general_construction_uses_Dirichlet':True,
            'local_2_3_5_11_balance_and_v3_unit_do_not_bound_K':True,
            'full_sigma_support_closure_asserted':False,
            'stronger_absence_extension_checked_through_prime':73,
            'stronger_extension_large_primality_not_claimed':True,
            'OPN_nonexistence_or_finiteness_proved':False}


def main():
    data=certificate();result=verify(data);negative=0
    for key,value in [('high_source_residues',[367,1578]),
                      ('uniform_abundance_upper',[2,1]),
                      ('proves_OPN_with_unbounded_K',True)]:
        bad=copy.deepcopy(data);bad[key]=value
        try:verify(bad)
        except AssertionError:negative+=1
        else:raise AssertionError('false obstruction scope accepted')
    bad=copy.deepcopy(data);bad['profiles'][1]['high_two_mod3'].pop()
    try:verify(bad)
    except AssertionError:negative+=1
    else:raise AssertionError('missing high source accepted')
    result['negative_checks_passed']=negative
    (ROOT/'research_round_20261025_K_obstructions.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    (ROOT/'research_round_20261025_K_obstructions_verified.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
