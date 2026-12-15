"""Check two disjoint extensions of the ordinary-prime sieve using exact arithmetic."""
import argparse
import csv
import hashlib
import json
import sys
from fractions import Fraction as F
from math import ceil, comb, factorial, floor, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
S = 10**18
L, U = 4*10**9, 2*10**12
HASH = {
    "factor-chain.csv": "97fb7aa9964bda8c2a693bc8c2e74362008778b18a7af431f41b7ad247df2495",
    "large-chain.csv": "a8500b2d258c0fea3ce661718440c5ce9d2e53678b5ffc954a1d0197874c6fba",
}
# Consecutive groups of 40 rows of the published suffix, last group 29 rows.
COUNTS = [1463073921, 1462661026, 1462161218, 1461725747, 1461263533, 1460894153,
          1460408209, 1459965566, 1459580588, 1459078912, 1458652254, 1458280463,
          1457847745, 1457436079, 1457034550, 1456585855, 1456254924, 1455872220,
          1455491187, 1455065611, 1454710691, 1454315852, 1453950510, 1453576975,
          1453175678, 1053307909]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def tables():
    def read(name, upper):
        path = HERE / name
        data = path.read_bytes().replace(b"\r\n", b"\n")
        require(hashlib.sha256(data).hexdigest() == HASH[name], name+" SHA-256")
        it = csv.reader(data.decode("ascii").splitlines())
        require(next(it) == ["lo", "hi", "baseline_count", "baseline_weight",
                             "marked_count", "marked_weight"], "header")
        rows, start = [], L
        for line in it:
            a, b, c, v, d, w = map(int, line)
            require(start == a and b-a == 10**9 and 0 <= d <= c <= (b-a)//2, "interval")
            for n, t in [(d, w), (c-d, v-w)]:
                require(n*((S+b-2)//(b-1)) <= t <= n*((S+a-1)//a), "weights outside range")
            rows.append((c, v, d, w))
            start = b
        require(start == upper, "wrong endpoint")
        return rows

    a, b = read("factor-chain.csv", U), read("large-chain.csv", 500*10**9)
    for x, y in zip(a, b):
        require(x[:2] == y[:2], "independent initial sieves disagree")
        require(x[2]+y[2] <= x[0] and x[3]+y[3] <= x[1], "excessive deductions")
    require((500*10**9)**2+500*10**9+1 < min(2**78, 318665857834031151167461)
            and L*L//3 > 300_000_000, "domain or disjointness")
    return [list(map(sum, zip(*t))) for t in (a, b)]


def lower_overlap(vs, sieve):
    # Rebuild an exact lower bound on the part below B of the smoothed majorant.
    if sieve:
        n, counts = 0, [0]*len(COUNTS)
        with sieve.open(encoding="utf8", newline="") as fp:
            for row in csv.DictReader(fp, delimiter="\t"):
                a, b = int(row["lower_exclusive"]), int(row["upper_inclusive"])
                if a < 4*10**13:
                    continue
                require(a == (4000+n)*10**10 and b == a+10**10 and
                        int(row["residue_limit"]) == 3000000, "original suffix block")
                counts[n//40] += int(row["survivors"])
                n += 1
        require(n == 1029 and counts == COUNTS, "suffix group counts")
    result = F(0)
    for i, count in enumerate(COUNTS):
        a = (4000+40*i)*10**10
        b = min(a+40*10**10, vs.B)
        x = 20*(F(2, 5)-vs.log_interval(F(vs.B, a))[1])
        prob = sum((-1)**j*comb(8, j)*max(F(0), x-j)**8 for j in range(9))/factorial(8)
        require(0 <= prob <= 1, "CDF")
        result += F(count, b)*prob*vs.log_interval(a)[0]/(vs.log_interval(b)[1]+F(1, 5))
    result *= 1-F(1, 10**10)
    require(result > F(68, 100000), "overlap lower bound")
    return floor(result*S)


def sharper_error(vs, base, density):
    rec = json.loads((base/"smoothed-sieve.json").read_text(encoding="utf8"))
    primes = [p for p in range(7, 801, 3) if vs.trial_prime(p)]
    terms = vs.sieve_tree(primes, rec["negative_nodes"])
    d, weights, original = vs.fourier_weights(terms)
    require(d == density and vs.DELTA == F(1, 5) and vs.ETA == F(1, 40) and vs.K == 8,
            "unexpected smoothing")
    first = vs.log_interval_b()-vs.DELTA
    exp_hi = 1+vs.DELTA+vs.DELTA**2/(2*(1-vs.DELTA/3))
    total = original*vs.TINY
    for f, weight in weights.items():
        c = F(7, 2) if f == 1 else F(3, 5)
        low = 3*(vs.log_upper(2*f)/2+c)+2*(vs.log_upper(29*f)/2+c)
        high = vs.log_upper(vs.HEIGHT+f)/2+c
        bound = 2/first*(exp_hi/isqrt(vs.B)*low + 3*high*(F(f, vs.HEIGHT)/vs.ETA)**vs.K)
        total += weight*F(ceil(S*(bound+vs.TINY)), S)
    return F(ceil(S*total), S)


def inputs(base, sieve=None, replay_indices=False):
    sys.path.insert(0, str(base.resolve()))
    import verify_smoothed_exponent as vs
    old = vs.verify(base, sieve=sieve, replay_indices=replay_indices)
    density = F(old["density"])
    aa, bb = tables()
    require(tuple(aa[j]+vs.FOUR_BILLION[j] for j in (0, 1)) == vs.PUBLISHED_PREFIXES[U],
            "ordinary prefix mismatch")
    h = old["finite_superset_count_lower"]-aa[2]-bb[2]
    v = old["finite_weight_upper_scaled"]-aa[3]-bb[3]
    require((h, v) == (186258403053, 31351033265789402), "finite sums")
    require(F(2, L-1)+F(2, 3000000)*vs.log_interval(F(U-1, L-1))[1] < F(5, 10**6),
            "Euler correction")
    overlap = lower_overlap(vs, sieve)
    sharp = sharper_error(vs, base, density)
    info = dict(factor=aa, large=bb, H=h, V=v, overlap_lower_scaled=overlap,
                error_upper_scaled=int(sharp*S), target=old["target_lower_scaled_1e18"])
    return vs, old, density, sharp, info


def check_caps(vs, old, d, sharp, info):
    def check(m, error, cut, power=None):
        z = 222*m
        require(z >= 2*10**10*vs.B and z > 10**20, "right cutoff")
        u = vs.support_estimate(m, z, info["H"], info["V"], d, error, power)
        u += F(5, 10**6)-cut
        hi = ceil(u*S)
        require(hi < info["target"], "insufficient saving for cap "+str(m))
        return [m, power, hi]

    old_err = F(old["error_upper_scaled_1e18"], S)
    cut = F(68, 100000)
    m = 245*10**26
    info["caps"] = [check(19*10**27, old_err, 0), check(m, sharp, cut)]
    for cap, power in [(7*10**23, 250), (15*10**26, 1000), (97*10**26, 3000)]:
        info["caps"].append(check(cap, sharp, cut, power))
    a = 163*10**26
    require(2*m+4-3*10**20 > 3*a, "ordinary count transfer")
    digits = 139*10**28
    require(a*vs.log_interval(3)[0]+2*m*(vs.log_interval(2*m)[0]-1) >
            digits*vs.log_interval(10)[1], "decimal size")
    vals = sorted([2383**j for j in range(8, 16)]+[2579*2383**j for j in range(7, 11)])
    require([v for v in vals if v <= a+1] == [2383**8, 2579*2383**7], "index filtering")
    info.update(A_exceeds=a, log10_N_exceeds=digits, remaining_smooth_indices=len(vals)-2)
    return info


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, default=HERE)
    parser.add_argument("--sieve", type=Path, help="check original sieve.tsv including the 26 groups")
    parser.add_argument("--replay-indices", action="store_true")
    return parser.parse_args()


if __name__ == "__main__":
    args = arguments()
    print(json.dumps(check_caps(*inputs(args.baseline, args.sieve, args.replay_indices)), indent=2))
