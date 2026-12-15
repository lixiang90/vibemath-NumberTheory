"""Separate 65-digit calculation by logarithmic derivatives of formal products."""
from decimal import Decimal as D, getcontext
import subprocess
import sys
from pathlib import Path
import json
from sympy import sieve

getcontext().prec = 65
here = Path(__file__).resolve().parent
data = json.loads(subprocess.check_output([sys.executable, "-B", "-O", str(here/"verify_erh_sieve.py"),
                                           *sys.argv[1:]]))
rows = data["rows_t_u_j_Glow_Whigh_main_error"]
degree = max(r[2] for r in rows)
H = [D(0)]*(degree+1)
W = [D(0)]*(degree+1)
for p in sieve.primerange(7, 3000001):
    if p % 3 != 1:
        continue
    j = (int(p)**16).bit_length()
    h = D(2)/(p-3)
    w = D(4*p-10)/(3*p-9)
    a, b = j*h, j*w
    for r in range(j,degree+1,j):
        H[r] += a
        W[r] += b
        a, b = -a*h, -b*w


def restore(s):
    out = [D(1)]
    for i in range(1,len(s)):
        out.append(sum(s[k]*out[i-k] for k in range(1,i+1))/i)
    from itertools import accumulate
    return list(accumulate(out))


H = restore(H)
W = restore(W)
S = D(10)**18
delta = D(213537706843887512319836263057)/679225364016116204016553824000
B = D(50290000000000)
a = B.ln()-D('0.2')
M = D(data["support_exceeds"])
Z = D(data["Z"])
main = delta*(34/a).ln()
err = D('0.000895022438798720')
for t,u,j,h,w,m,e in rows:
    if not (D(h)/S <= H[j] <= D(h)/S+D('1e-9') and D(w)/S >= W[j] >= D(w)/S-D('1e-6')):
        raise ArithmeticError((t,j,h,H[j],w,W[j]))
    t, u = D(t), D(u)
    logQ = j*D(2).ln()/16
    mass = (u/t).ln()/H[j]
    error = (W[j]/H[j])**2*(D('1.001')*D('1.136')*D('1.8')*(logQ+D('3.3'))*
                            (-t/2).exp()/(t-3) + 100*(D('2.2')-t).exp())
    if not (mass <= m/S and error <= e/S):
        raise ArithmeticError((j,m,mass,e,error))
    main += mass
    err += error
v = D(31351033265789402)/S + (M-186258403053)/(Z-1) + D(1)/2999999 + D('0.000005')-D('0.00068')
upper = v+B/(B-1)*Z/(Z-1)*(main+err)
if not (main <= data["main_upper_scaled"]/S and err <= data["error_upper_scaled"]/S and
        upper <= data["upper_scaled"]/S < (D(4)/3).ln()):
    raise ArithmeticError((main,err,upper))
print("PASS",len(rows),"segments")
print("main", main)
print("error",err)
print("total",upper)
print("margin",(D(4)/3).ln()-upper)
