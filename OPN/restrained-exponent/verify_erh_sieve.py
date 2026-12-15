"""Rational verification of the conditional ERH bound, including the finite sieve."""
from fractions import Fraction as F
from math import ceil
import json

from verify_pair_sieve import S, arguments, inputs, require

K = 16
SEGMENTS = [(34, 197), (38, 220), (42, 243), (46, 266), (50, 289), (54, 312),
            (58, 335), (62, 363), (66, 388), (70, 412), (74, 437), (78, 461),
            (82, 486), (86, 510), (90, 535), (94, 559), (98, 587), (103, 618)]
END = 108
Z = 116*10**45


def make_tables(n=3_000_000, k=K, bits=40):
    from math import isqrt
    flags = bytearray(b"\x01")*(n+1)
    for p in range(2, isqrt(n)+1):
        if flags[p]:
            flags[p*p::p] = bytes((n-p*p)//p+1)
    g = [0]*(bits*k+1)
    g[0] = 10**18
    w = g.copy()
    for p in range(7,n+1,3):
        if not flags[p]:
            continue
        step = (p**k-1).bit_length()
        h = (p-3)//2
        # Local L1 norm (4/3-2/(p-1))/(1-2/(p-1)) = (4p-10)/(3p-9).
        num, den = 4*p-10, 3*p-9
        for i in range(bits*k, step-1, -1):
            g[i] += g[i-step]//h
            w[i] += (w[i-step]*num+den-1)//den
    from itertools import accumulate
    return list(accumulate(g)),list(accumulate(w))


def exp_neg(x):
    # exp(-x) <= (sum_{i=0}^90 (x/8)^i/i!)^(-8).
    require(0 <= x <= 108, "unexpected exponent")
    a = F(1)
    for j in range(90, 0, -1):
        a = 1+a*F(x, 8*j)
    scale = 10**72
    return F(ceil(scale/a**8), scale)


def check():
    args = arguments()
    vs, _, density, sharp, finite = inputs(args.baseline, args.sieve, args.replay_indices)
    a, z = vs.log_interval_b()-vs.DELTA, vs.log_interval(Z)[1]+F(1, 400)
    log2 = vs.log_interval(2)[1]
    require(END >= z+1-vs.log_interval(4)[0] and Z > 2*10**10*vs.B, "upper ramp")
    require(a < SEGMENTS[0][0]-2 and vs.B == 50290000000000, "lower ramp")
    require(exp_neg(2) < F(136, 1000), "segment endpoint")
    # Elementary estimates used for the kernel and the zero count.
    num = F(70, 236)+F(110, 393)+F(2040, 131)
    den = 1+F(100, 240)+F(100, 396)+F(400, 142)
    require(num/den < F(37, 10), "logarithmic derivative")
    require(F(37, 10)-F(1, 2)+F(1, 16) < F(33, 10), "archimedean terms")
    require(236**4 < 32*100**4 < 240**4 and 393**4 < 243*100**4 < 396**4
            and 131**4 < 3*100**4 and 142**4 > 4*100**4, "fourth roots")
    require(log2 < F(7, 10) and vs.log_interval(3)[1] < F(11, 10), "small logs")
    require(exp_neg(2) < F(1, 5), "hyperbolic derivative")
    # sinh(1) <= 1+1/6+1/(120*(1-1/42)).
    require((1+F(1, 6)+F(42, 120*41))**2 < F(139, 100), "sinh(1)")
    require((F(27, 10)*F(1, 2)/F(13, 16))**2 > F(239, 100), "large ordinate")
    require(1/(1-F(1, 1600)) < F(1001, 1000), "smoothing transform")
    g, w = make_tables()
    last = density
    main = density * vs.log_interval(SEGMENTS[0][0]/a)[1]
    error = sharp
    rows = []
    for (t, j), (u, _) in zip(SEGMENTS, SEGMENTS[1:]+[(END, 0)]):
        require(u-t >= 4 and 34 <= t < u <= END and 0 < j <= K*40, "segment")
        d = F(S, g[j])
        require(d <= last, "telescoping densities")
        last = d
        m = d*vs.log_interval(F(u,t))[1]
        q = F(j,K)*log2
        require(8 < q < 28, "conductor")
        single = (F(1001,1000)*F(1136,1000)*F(9,5)*(q+F(33,10))*exp_neg(F(t,2))/(t-3)
                  + 100*exp_neg(t-F(11,5)))
        err = F(w[j],g[j])**2*single
        main += m
        error += err
        rows.append([t, u, j, g[j], w[j], ceil(m*S), ceil(err*S)])
    cap = 301*10**42
    exponent = 2*10**44
    total = F(finite["V"],S)+F(cap-finite["H"],Z-1)+F(1,2999999)+F(5,10**6)-F(68,100000)
    total += F(vs.B,vs.B-1)*F(Z,Z-1)*(main+error)
    hi = ceil(S*total)
    require(hi < finite["target"], "conditional bound fails")
    require(2*cap+4-3*10**20 > 3*exponent, "transfer to A")
    vals = sorted([2383**j for j in range(9,16)]+[2579*2383**j for j in range(8,11)])
    survivors = [x for x in vals if x > exponent+1]
    require(survivors == [2383**14,2383**15], "index filtering")
    digits = 265*10**44
    require(exponent*vs.log_interval(3)[0]+2*cap*(vs.log_interval(2*cap)[0]-1) >
            digits*vs.log_interval(10)[1], "size bound")
    return dict(assumption="ERH for cyclotomic fields", Z=Z, support_exceeds=cap,
                A_exceeds=exponent, log10_N_exceeds=digits, main_upper_scaled=ceil(S*main),
                error_upper_scaled=ceil(S*error), upper_scaled=hi, target=finite["target"],
                remaining_indices=survivors, rows_t_u_j_Glow_Whigh_main_error=rows)


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
