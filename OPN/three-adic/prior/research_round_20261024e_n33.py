"""Standard-library certificate for the n_A=33 Phi_11 support exclusion.

The analytic lemmas and their exact hypotheses are in the companion Markdown.
This checker validates both integer polynomial Bezout identities, all finite
prime alternatives, and both j=1 and j=2 infinite power-gap bounds.
It does NOT claim the whole n_A=33 class is excluded.
"""
from __future__ import annotations
import argparse
import copy
import json
from fractions import Fraction
from math import isqrt, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEM = 'research_round_20261024e_n33'

def prime64(n):
    if n < 2:
        return False
    for p in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n % p == 0:
            return n == p
    assert n < 2**64
    d, s = n-1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2,325,9375,28178,450775,9780504,1795265022):
        if a % n == 0:
            continue
        x = pow(a,d,n)
        if x in (1,n-1):
            continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1:
                break
        else:
            return False
    return True

def trim(a):
    a = list(a)
    while len(a)>1 and not a[-1]:
        a.pop()
    return a

def add(a,b):
    c=[0]*max(len(a),len(b))
    for i,x in enumerate(a): c[i]+=x
    for i,x in enumerate(b): c[i]+=x
    return trim(c)

def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): c[i+j]+=x*y
    return trim(c)

def scale(a,k): return trim([x*k for x in a])

def rem(a,b):
    a=trim(a)
    assert b[-1] == 1
    while len(a)>=len(b):
        d=len(a)-len(b); t=a[-1]
        for i,x in enumerate(b): a[d+i]-=t*x
        a=trim(a)
    return a

def R(x): return x*x+x+1

def polyvalue(a,x,m=None):
    z=0
    for c in reversed(a):
        z=z*x+c
        if m: z%=m
    return z

def fracrow(x): return [x.numerator,x.denominator]

def gaprow(j):
    assert j in (1,2)
    b=145861
    if j==1:
        K=(27*661)**5
        lower=Fraction(999*1000**19,1001**20)*K
        low,high,slope=4,5,5
    else:
        K=(9*661)**10
        lower=Fraction(999*1000**19,1003**20)*K
        low,high,slope=7,8,10
    return {'j':j,'A_min':1000,'B':b,'slope':slope,
            'offsets':[low,high],'constant':K,'lower':fracrow(lower)}

def build():
    bez=json.loads((HERE/(STEM+'_bezout.json')).read_text(encoding='utf-8-sig'))
    bridge_candidates=[463,6410449,44195383]
    return {
        'model':{'n_A':33,'A_min':1000,'ordinary_1mod3_count':2,
                 'all_1mod3_primes':['A','B','P','Q'],'ordinary_exponent':2},
        'support_roles':['B_in_G','B_in_R0','B_in_H'],
        'bezout':bez,
        'bridge_candidates':bridge_candidates,
        'bridge_discriminants':[
            {'B':b,'e':e,'discriminant':12*b**e-3,
             'floor_sqrt':isqrt(12*b**e-3)}
            for b in bridge_candidates for e in (1,2)],
        'Q_candidates':[661,100927531],
        'Q_large_absent_divisors':[13,31],
        'Q661':{'output_prime':145861,'output_factorization':{'3':1,'145861':1},
                'A_role_pow11_mod661':pow(145861,11,661),
                'P_role_R_mod661':R(145861)%661,
                'low_B_constant':1332},
        'power_gaps':[gaprow(1),gaprow(2)],
        'Phi11_has_no_1mod3_prime_divisor':True,
        'entire_n33_excluded':False,
        'imposed_unknown_exponent_ceiling':None,
        'dependencies':['ordinary capacities','A>=1000','Nagell R(x)=3y^e implies e<=2'],
    }

def verify(data):
    assert data['model']=={'n_A':33,'A_min':1000,'ordinary_1mod3_count':2,
            'all_1mod3_primes':['A','B','P','Q'],'ordinary_exponent':2}
    assert data['support_roles']==['B_in_G','B_in_R0','B_in_H']
    assert data['Phi11_has_no_1mod3_prime_divisor'] is True
    assert data['entire_n33_excluded'] is False
    assert data['imposed_unknown_exponent_ceiling'] is None
    r=[1,1,1]; g=[1]*11
    h=[1,-1,0,1,-1,0,1,-1,0,1,-1,1,0,-1,1,0,-1,1,0,-1,1]
    target=[0]*23
    target[0]=target[11]=target[22]=1
    assert mul(r,h)==target
    assert rem(h,r)==[0,-11]
    assert rem(add(mul(mul(h,h),h),[1331]),r)==[0]
    f=add(add(mul(r,r),scale(r,3)),[9])
    cube=add(mul(mul(r,r),r),[-27])
    for name,first,second in [('HF',h,f),('Gcube',g,cube)]:
        row=data['bezout'][name]
        assert row['first']==first and row['second']==second
        assert add(mul(row['U'],first),mul(row['V'],second))==[row['constant']]
        fs={int(p):e for p,e in row['constant_factors'].items()}
        assert prod(p**e for p,e in fs.items())==row['constant']
        assert all(e>0 and prime64(p) for p,e in fs.items())
    bridge=sorted(int(p) for p in data['bezout']['HF']['constant_factors']
                  if int(p)>=73 and int(p)%3==1)
    assert bridge==data['bridge_candidates']==[463,6410449,44195383]
    expected=[]
    for b in bridge:
        for e in (1,2):
            d=12*b**e-3; z=isqrt(d)
            assert z*z<d<(z+1)**2
            expected.append({'B':b,'e':e,'discriminant':d,'floor_sqrt':z})
    assert data['bridge_discriminants']==expected
    qs=sorted(int(p) for p in data['bezout']['Gcube']['constant_factors']
              if int(p)>=73 and int(p)%3==1)
    assert qs==data['Q_candidates']==[661,100927531]
    assert data['Q_large_absent_divisors']==[13,31]
    assert all(R(100927531)%p==0 and prime64(p) for p in (13,31))
    qrow=data['Q661']; b=qrow['output_prime']
    assert b==145861 and prime64(b)
    assert qrow['output_factorization']=={'3':1,'145861':1}
    assert R(661)==3*b
    assert qrow['A_role_pow11_mod661']==pow(b,11,661)==660
    assert qrow['P_role_R_mod661']==R(b)%661==589
    assert qrow['low_B_constant']==1332 and 1332%b!=0
    assert 1332==2**2*3**2*37 and prime64(37)
    # At A=1000 the generic separation estimates are already strict.
    assert Fraction(999,1000)*1000**20>4*1000**4
    gaps=data['power_gaps']
    assert len(gaps)==2
    for row,j in zip(gaps,(1,2)):
        assert row==gaprow(j)
        low,high=row['offsets']; L=Fraction(*row['lower']); K=row['constant']
        assert row['slope']==5*j and high==low+1
        assert b**low<L<K<b**high
    return {'ok':True,'Phi11_has_no_1mod3_prime_divisor':True,
            'whole_n33_excluded':False,'bezout_identities':2,
            'bridge_discriminants':6,'power_gap_j_cases':[1,2],
            'unknown_exponent_ceiling':None}

def negative_checks(data):
    bad=[]
    for label,mut in [
        ('missing_j2',lambda d:d['power_gaps'].pop()),
        ('missing_bridge_e2',lambda d:d['bridge_discriminants'].pop()),
        ('bad_bezout',lambda d:d['bezout']['HF']['U'].__setitem__(0,0)),
        ('whole_class_overclaim',lambda d:d.__setitem__('entire_n33_excluded',True)),
    ]:
        d=copy.deepcopy(data); mut(d)
        try: verify(d)
        except AssertionError: bad.append(label)
        else: raise AssertionError('negative test accepted: '+label)
    return bad

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--write',action='store_true')
    ap.add_argument('--certificate',type=Path,default=HERE/(STEM+'.json'))
    args=ap.parse_args()
    if args.write:
        data=build()
        args.certificate.write_text(json.dumps(data,indent=2)+'\n',encoding='utf-8')
    else:
        data=json.loads(args.certificate.read_text(encoding='utf-8-sig'))
    result=verify(data); result['negative_checks']=negative_checks(data)
    print(json.dumps(result,indent=2))

if __name__=='__main__': main()
