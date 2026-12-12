"""Independent proof-tree checker for opn_branch_sieve certificates.

Standard library only; no generator import, SymPy, factorization or exponent
search. Closed trees are checked by exhaustive logical covers, not flags.
"""
from __future__ import annotations
import argparse
import copy
import json
from fractions import Fraction as F
from math import gcd,lcm,prod,isqrt
from pathlib import Path
import sys

if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)


def prime64(n):
    """Deterministic Miller--Rabin for integers strictly below2^64."""
    if n<2:return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%p==0:return n==p
    assert n<2**64
    d=n-1;s=0
    while d%2==0:d//=2;s+=1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a%n==0:continue
        x=pow(a,d,n)
        if x in (1,n-1):continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1:break
        else:return False
    return True


def h(p,a):return F(p**(a+1)-1,(p-1)*p**a)
def value(p,d):return (p**d-1)//(p-1)
def v(n,p):
    ans=0
    while n%p==0:n//=p;ans+=1
    return ans
def order(p):return next(i for i in range(1,11) if pow(p,i,11)==1)


class Context:
    def __init__(self,ell,K):
        self.index=ell;self.limit=K
        self.known={3,5,11};self.high={3,11};self.ordinary=set()
        self.sums={};self.components=set();self.requirements={11:{ell}};self.bans={}
        self.supplier=None
    def undecided(self):return self.known-self.high-self.ordinary-{5}
    def exponent11_lower(self):
        m=lcm(*self.requirements.get(11,{1}));k=max(1,(self.sums.get(11,0)+m)//m)
        if k%2==0:k+=1
        return max(4,m*k-1)


def bounds(c):
    answer={}
    for p in sorted(c.high-{3,11}):
        o=order(p);forbidden=c.bans.get(p,set())
        if o not in [1,5] or (o==5 and 5 in forbidden):answer[p]=(0,o,0);continue
        unit=v(value(p,5),11) if o==5 else 0
        answer[p]=(unit if 11 in forbidden else None,o,unit)
    return answer


def suppliers(c):return sorted(p for p in c.high if p%5==1 and 5 not in c.bans.get(p,set()))
def set_supplier(c,p):
    c.supplier=p;c.requirements.setdefault(p,set()).add(5)
    for q in c.high:
        if q!=p and q%5==1:c.bans.setdefault(q,set()).add(5)


class Checker:
    def __init__(self,data):
        model=data['model']
        assert model=={'t':4,'Euler_prime':5,'Euler_exponent':1,'K':model['K'],'known_high':[3,11]}
        assert model['K']>=2 and data['imposed_unknown_exponent_ceiling'] is None
        assert data['entire_K_excluded'] is False
        self.K=model['K'];self.proven=set();self.counts={}
        self.analytic_rows=data.get('analytic_rows',[])
        for node in sorted(data['prime_nodes'],key=lambda x:x['p']):
            p=node['p'];fs={int(q):int(e) for q,e in node['factors'].items()}
            known=prod(q**e for q,e in fs.items())
            assert p>=2**64
            if node.get('method','lucas')=='pocklington':
                assert (p-1)%known==0 and known*known>p
            else:
                assert node.get('method','lucas')=='lucas' and known==p-1
            for q,e in fs.items():
                assert q<p and e>0 and self.prime(q)
                a=node['bases'][str(q)]
                assert pow(a,p-1,p)==1 and gcd(pow(a,(p-1)//q,p)-1,p)==1
            self.proven.add(p)
        core=h(3,4)*h(5,1)*h(11,4)
        small=[q for q in range(7,74) if all(q%r for r in range(2,isqrt(q)+1))]
        self.absent={q for q in small if q!=11 and core*h(q,2)>2}
        assert sorted(self.absent)==data['absent_primes']

    def prime(self,p):return p in self.proven or (p<2**64 and prime64(p))

    def event(self,c,event):
        rule=event['rule'];self.counts[rule]=self.counts.get(rule,0)+1
        if rule=='emit':
            p,d=event['p'],event['d']
            assert self.prime(d) and (p,d) not in c.components
            allowed=(p,d) in {(3,5),(5,2)} or (p in c.ordinary and d==3) or (p in c.high-{3} and d in c.requirements.get(p,set()))
            assert allowed
            n=value(p,d);fs={int(q):int(e) for q,e in event['factors'].items()}
            assert all(e>0 and self.prime(q) for q,e in fs.items())
            assert n%prod(q**e for q,e in fs.items())==0
            c.components.add((p,d))
            for q,e in fs.items():
                c.sums[q]=c.sums.get(q,0)+e
                if q!=2:c.known.add(q)
        elif rule=='ban_index_absent':
            p,d,q=event['p'],event['d'],event['q']
            assert p in c.high-{3} and d in [5,11] and q in self.absent
            assert sum(pow(p,i,q) for i in range(d))%q==0
            c.bans.setdefault(p,set()).add(d)
        elif rule=='high_from_load':
            p=event['p'];assert p in c.undecided() and c.sums.get(p,0)>2
            c.high.add(p)
        elif rule=='high_from_absent_output':
            p,q=event['p'],event['q']
            assert p in c.undecided() and q in self.absent and value(p,3)%q==0
            c.high.add(p)
        elif rule=='ordinary_from_slots':
            p=event['p'];assert p in c.undecided() and len(c.high)==c.limit
            c.ordinary.add(p)
        elif rule=='unique_five':
            p=event['p'];assert len(c.high)==c.limit and c.supplier is None and suppliers(c)==[p]
            set_supplier(c,p)
        elif rule=='capacity_forces_indices':
            assert len(c.high)==c.limit
            cap=bounds(c);unbounded=[p for p,x in cap.items() if x[0] is None]
            finite=sum(x[0] for x in cap.values() if x[0] is not None)
            assert len(unbounded)==1 and c.exponent11_lower()-2>finite
            p=unbounded[0];o,e=cap[p][1:];need=c.exponent11_lower()-2-finite
            derived=({11} if o==1 else {5}|({11} if need>e else set()))-c.requirements.get(p,set())
            assert event['p']==p and event['indices']==sorted(derived) and derived
            c.requirements.setdefault(p,set()).update(derived)
        else:raise AssertionError('Unknown event '+rule)

    def leaf(self,c,end):
        rule=end['rule'];self.counts[rule]=self.counts.get(rule,0)+1
        if rule=='open':return False
        if rule=='too_many_high':assert len(c.high)>c.limit
        elif rule=='absent_prime':assert end['p'] in c.known&self.absent
        elif rule=='valuation_overflow':
            p=end['p'];a={2:1,3:4,5:1}.get(p,2 if p in c.ordinary else None)
            assert a is not None and end['cap']==a and c.sums.get(p,0)>a
        elif rule=='ordinary1_budget':assert sum(p%3==1 for p in c.ordinary)>3
        elif rule=='index_conflict':
            p,d=end['p'],end['d'];assert d in c.requirements.get(p,set())&c.bans.get(p,set())
        elif rule=='abundance_lower':
            ps=end['primes'];assert len(set(ps))==len(ps) and set(ps)<=c.known
            lower=F(1)
            for p in ps:lower*=h(p,1 if p==5 else 4 if p in c.high else 2)
            assert lower>2
        elif rule=='eleven_capacity':
            assert len(c.high)==c.limit
            cap=bounds(c);assert all(x[0] is not None for x in cap.values())
            assert sum(x[0] for x in cap.values())<c.exponent11_lower()-2
        elif rule=='no_five_supplier':assert len(c.high)==c.limit and not suppliers(c)
        elif rule=='abundance_upper':
            from verify_opn_analytic import upper_leaf
            return upper_leaf(self,c,end)
        else:raise AssertionError('Unknown leaf '+rule)
        return True

    def branches(self,c,branch):
        kind=branch['kind']
        if kind in ('free_high','two_free_high'):
            from verify_opn_analytic import cover_actions
            return cover_actions(self,c,branch)
        if kind=='status':
            p=branch['p'];assert p in c.undecided()
            return [{'kind':'high','p':p},{'kind':'ordinary','p':p}]
        if kind=='five':
            assert len(c.high)==c.limit and c.supplier is None
            candidates=suppliers(c);assert candidates==branch['candidates'] and candidates
            return [{'kind':'five','p':p} for p in candidates]
        if kind=='eleven':
            assert len(c.high)==c.limit
            cap=bounds(c)
            units=sum(x[2] for x in cap.values() if x[0]!=0)
            active=any(11 in c.requirements.get(p,set()) and (x[1]==1 or 5 in c.requirements.get(p,set())) for p,x in cap.items() if x[0]!=0)
            candidates=[p for p,x in cap.items() if x[0] is None]
            assert c.exponent11_lower()-2>units and not active
            assert candidates==branch['candidates'] and candidates
            # Residual capacity beyond every possible unit term forces at
            # least one contributing provider to have an11-divisible index.
            # The cover can overlap; requiring every child closed is sound.
            return [{'kind':'eleven','p':p} for p in candidates]
        raise AssertionError('Unknown branch '+kind)

    def assume(self,c,action):
        kind=action['kind']
        if kind=='free_block':return
        p=action['p']
        if kind=='high':assert p in c.undecided();c.high.add(p)
        elif kind=='free_high':
            assert self.prime(p) and p>=73 and p not in c.high|c.ordinary
            c.known.add(p);c.high.add(p)
        elif kind=='ordinary':assert p in c.undecided();c.ordinary.add(p)
        elif kind=='five':assert p in suppliers(c);set_supplier(c,p)
        elif kind=='eleven':
            assert p in c.high-{3,11} and order(p) in [1,5]
            c.requirements.setdefault(p,set()).add(11)
            if order(p)==5:c.requirements[p].add(5)
        else:raise AssertionError(kind)

    def replay(self,c,proof):
        for event in proof['trace']:self.event(c,event)
        assert not c.high&c.ordinary and c.high|c.ordinary<=c.known
        if 'end' in proof:
            assert 'branch' not in proof and 'children' not in proof
            return self.leaf(c,proof['end'])
        actions=self.branches(c,proof['branch']);children=proof['children']
        assert 0<len(children)<=len(actions)
        results=[]
        for expected,child in zip(actions,children):
            assert child['action']==expected
            nxt=copy.deepcopy(c);self.assume(nxt,expected)
            results.append(self.replay(nxt,child['proof']))
        return len(children)==len(actions) and all(results)

    def verify(self,data):
        seen=set();closed=[];opened=[]
        for record in data['records']:
            ell=record['index'];assert ell>=3 and self.prime(ell) and ell not in seen
            seen.add(ell);actual=self.replay(Context(ell,self.K),record['proof'])
            assert actual==record['closed']
            (closed if actual else opened).append(ell)
        return {'K':self.K,'closed':closed,'open':opened,'rule_counts':self.counts,
                'proved_large_primes':len(self.proven)}


def verify_file(path):
    data=json.loads(Path(path).read_text(encoding='utf8'))
    checker=Checker(data);return checker.verify(data)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('certificate',nargs='?',default='opn_branch_sieve_certificates.json')
    ap.add_argument('--report')
    ap.add_argument('--text-report')
    args=ap.parse_args();report=verify_file(args.certificate)
    print('Independent proof-tree verification PASSED.')
    print('K=',report['K'],'closed=',len(report['closed']),'open=',len(report['open']))
    print('Verified exclusions:',report['closed'])
    print('Rules:',report['rule_counts'])
    if args.report:Path(args.report).write_text(json.dumps(report,indent=2),encoding='utf8')
    if args.text_report:
        closed=report['closed'];opened=report['open']
        lines=['奇完全数自动分支筛：独立核验结果',
               '适用前提：3^4恰好整除N，5|N；沿用已证明的Euler分量5^1与3、11为高分量的归约。',
               f'本次高分量数量K={report["K"]}；检验的是素指标ell是否能够整除a11+1。',
               f'证书：{Path(args.certificate).resolve()}',
               f'共核验{len(closed)+len(opened)}个指标；已关闭{len(closed)}个，未关闭{len(opened)}个。',
               '所有未知指数无预设上限。下列结果只在上述条件子类中成立。',
               '', '已证明不整除a11+1的新增素指标：']
        for i in range(0,len(closed),10):lines.append(', '.join(map(str,closed[i:i+10])))
        if report['K']==4:
            possible=67
            while not prime64(possible) or possible in closed:possible+=1
            lines+=['', '结合本项目前文已证明的所有不超过61的素指标禁令，得到：',
                    f'a11+1的每个素因子至少{possible}，a11至少{possible-1}。',
                    '这里没有把扫描终点当成数学上界；第一个未排除指标必须保留。']
        lines+=['','未关闭指标（不表示存在完全数）：',', '.join(map(str,opened)),
                '', '范围与限制：',
                '当前未覆盖所有3整除的奇完全数；尚未排除整个K子类。',
                '高分量的4仅用于已知最小指数的丰度下界，并非其实际指数上限。',
                '普通1 mod3分量至多3个，但未给普通分量总数设上限。',
                '分解失败、未认证大余因子、搜索预算耗尽只会使分支保持未关闭。',
                '自由高底数覆盖与完整混合无穷丰度已接入可选解析模块；未覆盖的配置和余因子块仍保留。']
        Path(args.text_report).write_text('\n'.join(lines)+'\n',encoding='utf8')


if __name__=='__main__':main()
