"""Standard-library replay of finite free-base covers and infinite mixed tails.

The pure-output count uses the n=3 Nagell--Ljunggren theorem stated in the
accompanying TeX. No numerical truncation of either mixed exponent is used.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt,prod
from verify_remaining_k4 import replay,mixed
from verify_configuration_i_closure import primes_small


def hh(p):return F(p*p+p+1,p*p)
def delta(a,x):return F(a*x,(a*x-2)*(a-1)*(x-1))
def pair(f):return F(*f)
@lru_cache(maxsize=32)
def small_primes(a,b):return tuple(primes_small(a,b))
def decode_rows(checker,rows):
    result=[]
    for row in rows:
        if isinstance(row,int):
            assert 0<=row<len(checker.analytic_rows)
            row=checker.analytic_rows[row]
        assert isinstance(row,dict);result.append(row)
    return result


def cover_actions(checker,c,branch):
    from verify_opn_branch_sieve import bounds,order
    z=branch['cover'];free=z.get('free_count',1)
    assert c.limit==4 and not c.undecided()
    if branch['kind']=='two_free_high':
        assert free==2 and c.high=={3,11};a=None
    else:
        assert free==1 and len(c.high)==3;a,=c.high-{3,11}
    cut=z['cut'];threshold=z['threshold']
    assert cut>=73 and threshold>=73 and z['A']==a
    rows=decode_rows(checker,z['rows']);assert [r['p'] for r in rows]==[p for p in small_primes(73,cut) if p!=a]
    receivers=[a] if a is not None and a%3==1 else []
    assert all(replay(r,receivers)[0] for r in rows)
    C=sorted({step['sigma'] for r in rows for step in r['trace']})
    assert set(map(int,z['factorizations']))==set(C)
    pool=set();blocks=set()
    for n in C:
        f=z['factorizations'][str(n)];fs={int(q):int(e) for q,e in f['factors'].items()}
        assert all(e>0 and checker.prime(q) for q,e in fs.items())
        rem=f['cofactor'];assert rem>=1 and prod(q**e for q,e in fs.items())*rem==n
        pool.update(fs)
        if rem>1:blocks.add(rem)
    mass=(delta(isqrt(threshold),isqrt(threshold)) if a is None else
          delta(isqrt(a),isqrt(threshold)) if a%3==1 else F(0))
    assert 0<=mass<1
    # At most 9+m<=11 ordinary components outside the two-receiver mixed part.
    highs=F(threshold,threshold-1)**2 if a is None else F(a,a-1)*F(threshold,threshold-1)
    upper=F(1331,675)*highs*F(cut,cut-1)**11/(1-mass)
    assert upper==pair(z['upper']) and upper<2
    caps=bounds(c);cap=caps[a][0] if a is not None else None
    needs11=a is not None and cap is not None and cap<c.exponent11_lower()-2
    def eligible(p):return p>=73 and p!=a and p not in c.ordinary and (not needs11 or order(p) in (1,5))
    candidates=sorted({p for p in small_primes(73,threshold) if eligible(p)}|{p for p in pool if eligible(p)})
    assert candidates==z['candidates'] and sorted(blocks)==z['blocks']
    # An unresolved cofactor covers all of its prime divisors, including huge
    # ones. Such a child is deliberately left open by the current generator.
    label='two_free_high_cover' if free==2 else 'finite_free_high_cover'
    checker.counts[label]=checker.counts.get(label,0)+1
    return ([{'kind':'free_high','p':p} for p in candidates]+
            [{'kind':'free_block','n':n} for n in sorted(blocks)])


def upper_leaf(checker,c,end):
    assert c.limit==4 and len(c.high)==4 and not c.undecided()
    z=end['bound'];cut=z['cut'];assert cut>=73
    receivers=sorted(p for p in c.high-{3,11} if p%3==1)
    rows=decode_rows(checker,z['rows']);expected=[p for p in small_primes(73,cut) if p not in c.high]
    assert [r['p'] for r in rows]==expected
    allowed=[]
    for row in rows:
        if row.get('unresolved'):
            assert row=={'p':row['p'],'unresolved':True}
            allowed.append(row['p']);continue
        rejected,seen=replay(row,receivers)
        if not rejected and row.get('abundance_rejection'):
            from verify_opn_branch_sieve import h
            low=h(3,4)*h(5,1)*h(11,4)
            for a in c.high-{3,11}:low*=h(a,4)
            for p in seen:low*=h(p,2)
            assert low>2;rejected=True
        if not rejected:allowed.append(row['p'])
    finite=[p for p in allowed if len(receivers)!=2 or not mixed(p,*receivers)]
    count=9+len(receivers);mass=F(0)
    if len(receivers)==2:
        a,x=receivers;aa,xx=isqrt(a),isqrt(x)
        # Mod5 may exclude every odd exponent of one receiver.
        if a%5==4 and x%5==1:aa=a
        elif x%5==4 and a%5==1:xx=x
        mass=delta(aa,xx)
        if z.get('omit_11',False):
            assert aa==isqrt(a) and xx==isqrt(x)
            assert isqrt(4*a*x-3)**2!=4*a*x-3
            mass-=F(1,isqrt(a*x)-1)
    else:assert not z.get('omit_11',False)
    assert 0<=mass<1
    upper=F(1331,675)
    for p in c.high-{3,11}:upper*=F(p,p-1)
    for p in (finite+[cut]*count)[:count]:
        upper*=hh(p) if p<cut else F(cut,cut-1)
    upper/=1-mass
    assert z['allowed']==allowed and z['finite_count']==count
    assert pair(z['mixed_log_upper'])==mass and pair(z['upper'])==upper and upper<2
    return True
