"""Independent replay for partial remaining-K4 results, no factoring or SymPy.

The analytic reductions, primitive-index count and infinite mixed sum are proved
in the TeX. This checker validates every finite coverage and arithmetic witness.
"""
from fractions import Fraction as F
from math import gcd,isqrt,prod
from pathlib import Path
import json
from verify_configuration_i_closure import prime64,primes_small,proper_power,strip

H=F(1331,675)

def h(p,a):return F(p**(a+1)-1,(p-1)*p**a)
def sigma(p,a):return (p**(a+1)-1)//(p-1)
def val(n,r):
    e=0
    while n%r==0:n//=r;e+=1
    return e
def delta(a,x):return F(a*x,(a*x-2)*(a-1)*(x-1))
def eligible(x,a):return x!=a and x>=73 and x%15==1 and (x%11==1 or pow(x,5,11)==1)

def replay(row,receivers,limit=3):
    receivers=set(receivers);p=row['p']
    assert prime64(p) and p>=73 and p not in receivers
    ordinary={p};ones={p} if p%3==1 else set();seen=set();loads={}
    for step in row['trace']:
        q=step['source']
        assert q in ordinary and q not in seen and q not in receivers
        seen.add(q);sig=q*q+q+1
        assert sig==step['sigma']
        conditional=step.get('conditional_prime_power')
        if conditional:
            assert len(ones)==limit-1
            rem=sig
            for r in [3,*sorted(receivers),*sorted(ones)]:rem=strip(rem,r)
            r,e=conditional['base'],conditional['exponent']
            assert r>1 and e>=1 and r**e==rem and not proper_power(r)
        outputs=[(int(r),int(e)) for r,e in step['outputs'].items()]
        assert all(r>1 and e>=1 for r,e in outputs)
        assert sig%prod(r**e for r,e in outputs)==0
        for r,e in outputs:
            if r in receivers|{3}:continue
            if r not in ordinary and (not conditional or r!=conditional['base']):assert prime64(r)
            if r<73 or r%3!=1:return True,seen
            ordinary.add(r);ones.add(r);loads[r]=loads.get(r,0)+e
            if len(ones)>limit or loads[r]>2:return True,seen
        if 'unallocated_cofactor' in step:
            assert len(ones)==limit
            rem=sig
            for r in [3,*sorted(receivers),*sorted(ones)]:rem=strip(rem,r)
            assert rem==step['unallocated_cofactor'] and rem>1
            return True,seen
    return False,seen

def mixed(p,a,x):
    if p%3!=2:return False
    rem=p*p+p+1;i=j=0
    while rem%a==0:rem//=a;i+=1
    while rem%x==0:rem//=x;j+=1
    return rem==1 and i>0 and j>0

def main():
    d=json.loads(Path('remaining_k4_certificates.json').read_text(encoding='utf8'))
    assert d['imposed_exponent_ceiling'] is None and not d['entire_K4_excluded']
    P=d['P'];assert P==30001
    big=set()
    for cert in d['large_prime_certificates']:
        n=cert['p'];fs={int(p):int(e) for p,e in cert['p_minus_1_factors'].items()}
        assert n>=2**64 and prod(p**e for p,e in fs.items())==n-1
        assert all(prime64(p) and e>=1 for p,e in fs.items())
        for p in fs:
            a=cert['bases'][str(p)]
            assert pow(a,n-1,n)==1 and gcd(pow(a,(n-1)//p,n)-1,n)==1
        big.add(n)
    assert len(big)==4
    def factors(n,fs):
        fs={int(p):int(e) for p,e in fs.items()}
        assert prod(p**e for p,e in fs.items())==n
        assert all(e>=1 and (p in big or prime64(p)) for p,e in fs.items())
        return set(fs)
    generic=d['generic_rows'];g={r['p']:r for r in generic}
    assert list(g)==primes_small(73,P) and len(g)==3225
    assert all(replay(r,[])[0] for r in generic)
    assert not [p for p in primes_small(73,191) if p%15==11 and (p%11==1 or pow(p,5,11)==1)]
    maxima=[]
    expected_As=[523,1093,398581,28878847,50544702849929377,6115909044841454629]
    assert [r['A'] for r in d['fixed_receiver_cases']]==expected_As
    for case in d['fixed_receiver_cases']:
        a=case['A'];assert prime64(a) and a%3==1 and isqrt(4*a-3)**2!=4*a-3
        adaptations={r['p']:r for r in case['baseline_adaptations']}
        required={p for p,row in g.items() if p!=a and any(z['sigma']%a==0 for z in row['trace'])}
        assert set(adaptations)==required
        assert all(replay(r,[a])[0] or r['reason']=='not excluded' for r in adaptations.values())
        base=[adaptations.get(p,row) for p,row in g.items() if p!=a]
        C=sorted({z['sigma'] for row in base if row['p']<1009 for z in row['trace']})
        assert C==case['cover'] and all(r['reason']!='not excluded' for r in base if r['p']<1009)
        assert set(map(int,case['factorizations']))==set(C)
        ps=set()
        for n in C:ps.update(factors(n,case['factorizations'][str(n)]))
        xs=sorted({p for p in primes_small(73,10000) if eligible(p,a)}|{p for p in ps if eligible(p,a)})
        assert xs==case['candidates'] and len(xs)==90
        core=H*F(a,a-1)
        assert core*F(10000,9999)*F(1009,1008)**10/(1-delta(isqrt(a),100))<2
        singles=sorted(r['p'] for r in base if r['reason']=='not excluded')
        single=core*F(191,190)
        for p in (singles+[P]*10)[:10]:single*=h(p,2) if p<P else F(P,P-1)
        assert single==F(*case['m1_upper']) and single<2
        custom={(v['X'],v['row']['p']):v['row'] for v in case['custom']}
        assert len(custom)==len(case['custom'])
        required=set();bounds={r['X']:r for r in case['pairs']}
        assert set(bounds)==set(xs)
        max_upper=F(0)
        for x in xs:
            allowed=[]
            for row in base:
                p=row['p']
                if p==x:continue
                if row['reason']!='not excluded' and not any(z['sigma']%x==0 for z in row['trace']):continue
                required.add((x,p));actual=custom[(x,p)]
                if actual['reason']=='not excluded':allowed.append(p);continue
                rejected,seen=replay(actual,[a,x])
                if not rejected:
                    assert actual['reason']=='forced abundance overflow'
                    lower=h(3,4)*h(5,1)*h(11,10)*h(a,4)*h(x,4)
                    for q in seen:lower*=h(q,2)
                    assert lower==F(actual['lower_num'],actual['lower_den']) and lower>2
            rec=bounds[x];assert allowed==rec['allowed']
            finite=[p for p in allowed if not mixed(p,a,x)]
            assert finite==rec['finite_allowed']
            mass=delta(isqrt(a),isqrt(x))
            if isqrt(4*a*x-3)**2!=4*a*x-3:
                assert isqrt(a*x)**2!=a*x
                omitted=F(1,isqrt(a*x)-1)
                assert omitted==F(*rec['omitted_11_term'])
                mass-=omitted
            else:assert rec['omitted_11_term'] is None
            assert 0<mass<1
            upper=core*F(x,x-1)/(1-mass)
            for p in (sorted(finite)+[P]*10)[:10]:upper*=h(p,2) if p<P else F(P,P-1)
            assert upper==F(rec['num'],rec['den']) and upper<2
            max_upper=max(max_upper,upper)
        assert set(custom)==required
        maxima.append((a,float(max_upper)))
    # First-high-receiver finite cover for the m=2 case, and high1 supplier
    # capacity pools for the forced-high2 cases (indices11 and31).
    first=d['first_receiver_cover'];C=sorted({z['sigma'] for row in generic if row['p']<1009 for z in row['trace']})
    assert C==first['C'] and len(C)==215
    ps=set()
    for n in C:ps.update(factors(n,first['factorizations'][str(n)]))
    Y=sorted({p for p in primes_small(73,10000) if p%3==1}|{p for p in ps if p>=73 and p%3==1})
    assert Y==first['Y'] and len(Y)==724 and len(ps)==242
    assert H*F(10000,9999)**2*F(1009,1008)**11/(1-delta(100,100))<2
    for z in [50159,1806113]:assert H*F(z,z-1)*F(10000,9999)*F(1009,1008)**10<2
    es=[val(y**4+y**3+y*y+y+1,11) for y in Y if y%15==1 and y%11!=1 and pow(y,5,11)==1]
    assert max(es)==d['high1_supplier_order5_max_e']==2
    # The m=1, high receiver79 case has no small ordinary source and hence
    # its other high (the sole5 and11 supplier) must be <10000.
    ad={r['p']:r for r in d['single79_adaptations']}
    required={p for p,row in g.items() if p<10007 and p!=79 and any(z['sigma']%79==0 for z in row['trace'])}
    assert set(ad)==required and all(replay(r,[79])[0] for r in ad.values())
    assert H*F(79,78)*F(10000,9999)*F(10007,10006)**10<2
    es2=[val(p**4+p**3+p*p+p+1,11) for p in primes_small(73,10000)
         if p%15==11 and p%11!=1 and pow(p,5,11)==1]
    assert max(es2)==d['high2_small_order5_max_e']==2
    base79=[ad.get(p,row) for p,row in g.items() if p<10007 and p!=79]
    C79=sorted({z['sigma'] for row in base79 for z in row['trace']})
    c79=d['index19_supplier_cover']
    assert C79==c79['C'] and len(C79)==1686 and c79['small_supplier_upper']==10**6
    bound79=H*F(79,78)*F(10**6,10**6-1)*F(10007,10006)**10/(1-delta(8,1000))
    assert bound79==F(c79['upper_num'],c79['upper_den']) and bound79<2
    # A raw finite first-high cover in m=1 does not require factoring its members.
    assert H*F(83,82)*F(10000,9999)*F(10007,10006)**10<2
    C1={z['sigma'] for row in generic if row['p']<10007 for z in row['trace']}
    assert len(C1)==1676
    # Exact arithmetic witnesses for reducing prime index divisors to the cases.
    for ell,r in [(11,1806113),(13,1093),(17,50544702849929377),
                  (19,6115909044841454629),(23,28878847),(29,523),(31,50159)]:
        assert prime64(r) and sigma(11,ell-1)%r==0
    for p,r in [(1806113,19),(50159,7),(50544702849929377,31),
                (6115909044841454629,79),(79,7),(28878847,7),(523,13),
                (1621,7),(32668561,7),(125613804731,7),(1866871,19),(13267,7)]:
        assert prime64(p) and prime64(r) and sigma(p,2)%r==0
    assert sigma(1093,2)==3*398581
    assert sigma(398581,2)==3*1621*32668561
    assert sigma(1621,4)==5*11*125613804731
    assert sigma(398581,4)%1866871==0
    assert sigma(1806113,10)%199==0 and sigma(199,2)==3*13267
    assert 199%5!=1 and 13267%5!=1 and 1806113%3==50159%3==2
    assert all(pow(p,5,11)!=1 for p in [523,398581,28878847,79,32668561,50159,1866871])
    assert pow(1093,5,11)==1 and 1093%11!=1 and val(1093**5-1,11)==1
    assert pow(1093,11,23)==1 and 1093%23!=1
    for p,r in [(50544702849929377,67),(6115909044841454629,23)]:
        assert p%11==1 and pow(p,11,r)==1 and p%r!=1
    print('Independent remaining-K4 replay PASSED: 3225 generic chains,')
    print('six fixed-receiver cases, each90 exhaustive unknown-supplier candidates;')
    print('all forced-abundance exclusions and complete mixed tails verified.')
    print('Maximum m=2 bounds:',maxima)
    print('215-integer/724-base first-high cover, four large-prime proofs, high2/root pools, and reduction witnesses passed.')
    print('Whole K=4 remains OPEN; no high exponent cap was used.')

if __name__=='__main__':main()
