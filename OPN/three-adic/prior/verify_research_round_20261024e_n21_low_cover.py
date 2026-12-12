"""Independent stdlib verification of the common pure-low receiver pool.

The final scope reported here is n_A=21 only. Other ell rows are discovery
material until their separate middle-layer lemmas are verified by a coordinator.
"""
from fractions import Fraction as F
from math import gcd, isqrt, prod
from pathlib import Path
import json

from verify_opn_branch_sieve import prime64
from verify_remaining_k4 import replay, delta, proper_power
from research_round_20261024e_n21 import verify as verify_middle

ROOT=Path(__file__).resolve().parent
PREFIX='research_round_20261024e_n21_low_cover'


def phi(p):return p*p+p+1


def read(suffix):return json.loads((ROOT/(PREFIX+suffix)).read_text())


def verify_primes(nodes):
    known=set()
    for node in nodes:
        p=node['p'];fs={int(q):int(e) for q,e in node['factors'].items()}
        assert p>=2**64 and p not in known
        assert all(e>=1 and q<p and (q in known or (q<2**64 and prime64(q))) for q,e in fs.items())
        f=prod(q**e for q,e in fs.items())
        assert (p-1)%f==0 and f*f>p
        assert node.get('method') in ('pocklington','lucas')
        if node['method']=='lucas':assert f==p-1
        assert set(map(int,node['bases']))==set(fs)
        for q in fs:
            a=node['bases'][str(q)]
            assert 1<a<p and pow(a,p-1,p)==1 and gcd(pow(a,(p-1)//q,p)-1,p)==1
        known.add(p)
    return known


def replay_big(row,A,B,certified):
    p=row['p'];receivers={A,B}
    assert p in certified or (p<2**64 and prime64(p))
    assert p>=73 and p not in receivers
    ordinary={p};ones={p} if p%3==1 else set();seen=set();loads={}
    for step in row['trace']:
        q=step['source'];assert q in ordinary and q not in seen and q not in receivers
        seen.add(q);sig=phi(q);assert sig==step['sigma']
        conditional=step.get('conditional_prime_power')
        if conditional:
            assert len(ones)==1
            rem=sig
            for r in {3,*receivers,*ones}:
                while rem%r==0:rem//=r
            r,e=conditional['base'],conditional['exponent']
            assert r>1 and e>=1 and r**e==rem and not proper_power(r)
        outputs=[(int(r),int(e)) for r,e in step['outputs'].items()]
        assert all(r>1 and e>=1 for r,e in outputs)
        assert sig%prod(r**e for r,e in outputs)==0
        for r,e in outputs:
            if r in receivers|{3}:continue
            if r not in ordinary and (not conditional or r!=conditional['base']):
                assert r in certified or (r<2**64 and prime64(r))
            if r<73 or r%3!=1:return True
            ordinary.add(r);ones.add(r);loads[r]=loads.get(r,0)+e
            if len(ones)>2 or loads[r]>2:return True
        if 'unallocated_cofactor' in step:
            assert len(ones)==2
            rem=sig
            for r in {3,*receivers,*ones}:
                while rem%r==0:rem//=r
            assert rem==step['unallocated_cofactor'] and rem>1
            return True
    return False


def verify_seed(seed,factors,known):
    assert seed['model']=='n_A in15,21,33,Phi3(A)=3 B^i,i1or2'
    assert seed['cut']==6001 and seed['ordinary_limit']==2
    assert len(seed['bounds'])==2
    for row,(i,A,B) in zip(seed['bounds'],[(1,1000,333667),(2,4366,2521)]):
        P=A*A//2;mass=delta(isqrt(A),isqrt(B))
        upper=F(1331,675)*F(83,82)*F(A,A-1)*F(B,B-1)*F(P,P-1)*F(6001,6000)**5/(1-mass)
        assert row=={'i':i,'A_lower':A,'B_lower':B,'large_ordinary_lower':P,
                     'mass':[mass.numerator,mass.denominator],'upper':[upper.numerator,upper.denominator]}
        assert upper<2
    assert all(isqrt(phi(A)//3)**2 != phi(A)//3 for A in range(1000,4366,3))
    rows=seed['rows']
    assert [r['p'] for r in rows]==[p for p in range(73,6001) if prime64(p)]
    assert len(rows)==763 and all(replay(r,(),limit=2)[0] for r in rows)
    outputs=sorted({s['sigma'] for r in rows for s in r['trace']})
    assert outputs==seed['outputs'] and len(outputs)==923
    assert [r['n'] for r in factors['decompositions']]==outputs
    pool=set()
    for row in factors['decompositions']:
        fs={int(p):int(e) for p,e in row['factors'].items()}
        assert row['cofactor']==1 and all(e>=1 and (p in known or (p<2**64 and prime64(p))) for p,e in fs.items())
        assert prod(p**e for p,e in fs.items())==row['n'];pool.update(fs)
    assert factors['blocks']==[] and sorted(pool)==factors['prime_pool'] and len(pool)==937
    return pool


def verify_roles(data,pool):
    expected=[]
    for r in sorted(pool):
        if r%3!=1:continue
        if r>=1000:expected.extend((r,'A',i) for i in (1,2))
        if r>=2521:expected.extend((r,'B',i) for i in (1,2))
    assert [(r['receiver'],r['role'],r['i']) for r in data['records']]==expected
    pairs=set()
    for row in data['records']:
        r,role,i,rule=row['receiver'],row['role'],row['i'],row['rule']
        if role=='A':
            A=r;M=phi(A)//3;B=M if i==1 else isqrt(M)
            if rule=='forward_nonsquare':
                assert i==2 and row['M']==M and row['root']==B and B*B<M<(B+1)**2;continue
        else:
            B=r;D=12*B**i-3;t=isqrt(D)
            if rule=='inverse_nonsquare':
                assert row['D']==D and row['root']==t and t*t<D<(t+1)**2;continue
            assert t*t==D;A=(t-1)//2
        assert row['A']==A and row['B']==B and phi(A)==3*B**i
        if rule=='scope_violation':
            assert A<(1000 if i==1 else 4366) or B<(333667 if i==1 else 2521) or A%3!=1 or B%3!=1;continue
        assert A>=(1000 if i==1 else 4366) and B>=(333667 if i==1 else 2521) and A%3==B%3==1
        if rule=='conditional_composite':
            n={'A':A,'B':B}[row['target']];w=row['witness']
            if w['kind']=='factor':assert 1<w['q']<n and n%w['q']==0
            else:assert w['kind']=='Fermat' and 1<w['base']<n and pow(w['base'],n-1,n)!=1
        else:
            assert rule=='candidate_pair';pairs.add((A,B,i))
    assert data['candidate_pairs']==[{'A':a,'B':b,'i':i} for a,b,i in sorted(pairs)]
    return pairs


def verify_pair(row,known):
    A,B,ell=row['A'],row['B'],row['ell'];proof=row['proof'];rule=proof['rule']
    assert ell==7
    H=(A**14+A**7+1)//phi(A)
    if rule=='open':return False
    if rule=='absent_sigma_factor':
        q=proof['q'];assert 7<=q<73 and q!=11 and prime64(q)
        assert sum(pow(A,j,q) for j in range(21))%q==0;return True
    if rule=='middle_one_mod3_witness':
        q=proof['q'];assert prime64(q) and q%3==1 and pow(A,7,q)==1 and A%q!=1;return True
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


def verify():
    middle=verify_middle(json.loads((ROOT/'research_round_20261024e_n21.json').read_text()))
    assert middle['Phi7_has_no_one_mod3_prime_factor']
    extras=read('_prime_closures.json');known=verify_primes(extras['prime_nodes'])
    pool=verify_seed(read('_seed.json'),read('_factors.json'),known)
    pairs=verify_roles(read('_roles.json'),pool)
    data=read('_final_pairs.json')
    rows=[row for row in data['records'] if row['ell']==7]
    assert [(r['A'],r['B'],r['i']) for r in rows]==sorted(pairs)
    closed,opened=[],[]
    for row in rows:
        (closed if verify_pair(row,known) else opened).append((row['A'],row['B']))
    assert data['entire_nA21_pure_low_layer_excluded']==(not opened)
    assert data['entire_nA21_excluded'] is False
    assert data['unknown_exponent_ceiling'] is None
    return {'verified':True,'ordinary_start_rows':763,'complete_high_break_integers':923,
            'certified_receiver_pool_size':len(pool),'role_cases_checked':len(read('_roles.json')['records']),
            'candidate_pairs_checked':len(rows),'open_pairs':opened,
            'entire_nA21_pure_low_layer_excluded':not opened,
            'entire_nA21_excluded':False,'unknown_exponent_ceiling':None}


if __name__=='__main__':
    result=verify()
    (ROOT/(PREFIX+'_verified.json')).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
