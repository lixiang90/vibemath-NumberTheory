from mpmath import iv
iv.dps=45
v=iv.mpf
E=iv.exp
log=iv.ln
D=v('1.99')
J={3:'646.38045',5:'396.37253',7:'264.25570',11:'308.54755',13:'230.08455'}
B={3:'3.23506',5:'3.47183',7:'4.23811',11:'4.05060',13:'4.93441'}
def run(P,g,r=None,b=None,exceptions=0, b_sieve_roles=None):
    alpha={j:v(0) for j in P}
    if r is not None: alpha[3]+=v(2)/(r-3)
    if b is not None: 
        for j in (P if b_sieve_roles is None else b_sieve_roles):
            alpha[j]+=v(j-1)/(b-j)
    k={}
    l={j: v(j-1)+v('.001') for j in P}
    err=v('1e-8')+exceptions*E(-g)
    cap=v('.694')
    for j in P:
        bj=v(B[j])
        c=(1+D)*v(J[j])/(bj+log(4000000))**(1+D)
        kj=(v('1.00001')+E(-2*bj))*v(2)**D/c*E(alpha[j])
        for m in [1,*P]:
            if j!=m: k[j,m]=kj if m==1 else kj/(m-(j if (m-1)%j==0 else 1))
    F={m:v(0) for m in [1,*P]}
    s={j:v(0) for j in P}
    for n in range(40):
        a=g*2**n; z0=2*a
        w={j:E(l[j]*s[j]) for j in P}
        for m in F:
            F[m]+=sum(k[j,m]*w[j]*((a-log(m))**(1-D)-(z0-log(m))**(1-D))/(D-1) for j in P if j!=m)
        for m in P:
            t=F[m]+err+sum(k[j,m]*w[j]/(z0-log(m))**D for j in P if j!=m)
            s[m]=cap if t.a>cap.b else t if t.b<cap.a else iv.mpf([t.a,cap.b])
    U=F[1]+err+sum(k[j,1]*E(l[j]*cap)/((D-1)*v(2**40*g)**(D-1)) for j in P)
    low=log(2)-1/(E(g)-1)
    for c in [r,b]:
        if c: low-=log(v(c)/(c-1))
    return U,low
if __name__ == "__main__":
    # Six baseline rows and the retained two-anchor bounds.
    for primes, g in [([3,5],58), ([3,7],83), ([5,7],98), ([3,5,7],125),
                      ([3,5,7,11],184), ([3,5,7,11,13],270)]:
        upper, lower = run(primes, g)
        if not upper.b < lower.a:
            raise ArithmeticError((primes, g, upper, lower))
        print(primes, g, upper, lower)
    for g,b0 in [(68,31), (59,181), (58,421), (58,841)]:
        upper, lower = run([3,5], g, 100000, b0)
        if not upper.b < lower.a:
            raise ArithmeticError((g, b0, upper, lower))
        print(g, b0, upper, lower)
    # Last sieve-loss class, split by the exception's classes modulo 3 and 5.
    for g, b0, roles in [(68, 31, [3, 5]), (103, 11, [5]),
                         (68, 41, [5]), (65, 19, [3]), (64, 17, [])]:
        upper, lower = run([3,5], g, 100000, b0, b_sieve_roles=roles)
        if not upper.b < lower.a:
            raise ArithmeticError((g, b0, roles, upper, lower))
        print(g, b0, roles, upper, lower)
