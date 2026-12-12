"""Exact five-component growth bound for the three short-index classes."""
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import copy
import json
from verify_opn_branch_sieve import prime64

ROOT=Path(__file__).resolve().parent


def build():
    L=2437
    p=max(q for q in range(73,L) if prime64(q))
    f=lambda x:x*x+x+1
    g=lambda x:f(x)//3
    M=g(g(f(p)))+1
    a=isqrt(M);mass=F(a*a,(a*a-2)*(a-1)**2)
    upper=F(1331,675)*F(83,82)*F(M,M-1)**2*F(L,L-1)**5/(1-mass)
    roots=[r for r in range(11) if sum(r**j for j in range(5))%11==0];mod=11
    for _ in range(2,27):
        roots=sorted(r+t*mod for r in roots for t in range(11)
                     if sum((r+t*mod)**j for j in range(5))%(11*mod)==0)
        mod*=11
    return {'scope':'W1,n_A in15,21,33','nonmixed_count_premise':5,
            'ordinary_cut':L,'largest_prime_below_cut':p,
            'minimum_high_upper_exclusive':M,'binary_bits':M.bit_length(),
            'mass':[mass.numerator,mass.denominator],'upper':[upper.numerator,upper.denominator],
            'hensel_level':26,'hensel_modulus':mod,'hensel_roots':roots,
            'smaller_high_Phi5_unit_upper':25,
            'requires_complete_C2_exclusions':True,
            'entire_short_classes_excluded':False}


def verify(data):
    assert data==build()
    assert data['scope']=='W1,n_A in15,21,33' and data['requires_complete_C2_exclusions'] is True
    assert data['largest_prime_below_cut']==2423 and data['ordinary_cut']==2437
    assert data['minimum_high_upper_exclusive']==44073830592963433663746122<2**86
    assert F(*data['upper'])<2
    assert min(data['hensel_roots'])>data['minimum_high_upper_exclusive']
    return {'verified':True,'minimum_high_upper_exclusive':data['minimum_high_upper_exclusive'],
            'binary_bits':86,'abundance_upper_decimal':float(F(*data['upper'])),
            'smaller_high_Phi5_unit_upper':25,
            'requires_complete_C2_exclusions':True,'entire_short_classes_excluded':False}


def main():
    data=build();result=verify(data);neg=0
    for key,value in [('largest_prime_below_cut',2422),('nonmixed_count_premise',4),
                      ('hensel_roots',data['hensel_roots'][:-1]),('entire_short_classes_excluded',True)]:
        bad=copy.deepcopy(data);bad[key]=value
        try:verify(bad)
        except AssertionError:neg+=1
        else:raise AssertionError('damaged growth certificate accepted')
    result['negative_checks_passed']=neg
    (ROOT/'research_round_20261024e_growth.json').write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    (ROOT/'research_round_20261024e_growth_verified.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
