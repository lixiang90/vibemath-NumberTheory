"""Build finite Dirichlet zero samples, then test relative coordinates.

Requires python-flint 0.9, numpy and scipy. Optional JSON contains exact
dyadic bracket endpoints. A reader of JSON rechecks counts and brackets.
The argument-count convention follows Elliott–Halberstam/verify.py.
Run without -O. No precomputed data or network access is needed.
"""
import argparse
from functools import lru_cache
import json
import math
from pathlib import Path

from flint import acb, arb, ctx, dirichlet_char
import numpy as np
from scipy.optimize import brentq
from scipy.special import digamma, roots_hermitenorm

T = 272
Q_LIST = (3, 5, 7, 11, 13)
SCALE = 2**42


def phase_change(chi, t, a=2., b=0.5):
    """Continuous variation of arg L from a+it to b+it, a>b."""
    mid = (a + b)/2
    center = chi.l_function(acb(mid, t))
    box = acb(arb(mid, (a - b)/2), t)
    if (center.conjugate() * chi.l_function(box)).real > 0:
        first = chi.l_function(acb(a, t))
        last = chi.l_function(acb(b, t))
        return (last * first.conjugate()).arg()
    if a - b < 2**-21:
        raise ArithmeticError("cannot enclose the horizontal variation")
    return phase_change(chi, t, a, mid) + phase_change(chi, t, mid, b)


def count_zeros(chi):
    def arg(t):
        return chi.l_function(acb(2, t)).arg() + phase_change(chi, t)
    phase = ((acb(0.5, T) + chi.parity()) / 2).lgamma().imag
    angle = T*(arb(chi.modulus()) / arb.pi()).log() + 2*phase
    result = ((angle + arg(T) - arg(-T)) / arb.pi()).unique_fmpz()
    if result is None:
        raise ArithmeticError("count not isolated")
    return int(result)


def hardy(chi, t):
    a = chi.hardy_z(t).real
    if not (a < 0 or a > 0):
        raise ArithmeticError("indeterminate sign")
    return float(a)


def locate(chi, target):
    @lru_cache(maxsize=None)
    def f(t):
        return hardy(chi, t)
    for n in (4, 8, 16, 32, 64, 128):
        samples = [(i/n, f(i/n)) for i in range(-T*n, T*n + 1)]
        brackets = [(a, b) for (a, va), (b, vb) in zip(samples, samples[1:])
                    if va * vb < 0]
        if len(brackets) == target:
            break
    else:
        raise ArithmeticError("sign changes do not exhaust count")
    out = []
    for a, b in brackets:
        x = brentq(f, a, b, xtol=1e-14, rtol=1e-15)
        j = round(x * SCALE)
        out.append([j - 4, j + 4])
    return out


def confirm(chi, data, target):
    if len(data) != target:
        raise ArithmeticError("count mismatch")
    prev = -T*SCALE
    for a, b in data:
        if not (isinstance(a, int) and isinstance(b, int)
                and prev <= a < b <= T*SCALE and b-a <= 8):
            raise ArithmeticError("invalid isolating interval")
        if hardy(chi, a/SCALE)*hardy(chi, b/SCALE) >= 0:
            raise ArithmeticError("not opposite signs")
        prev = b


def build_tables(path=None, output=None):
    ctx.prec = 88
    data = json.loads(Path(path).read_text(encoding="ascii")) if path else {}
    tables = {}
    for q in Q_LIST:
        for m in range(2, q):
            key = f"{q}.{m}"
            inv = pow(m, -1, q)
            if inv < m:
                tables[q, m] = -tables[q, inv][::-1]
                continue
            chi = dirichlet_char(q, m)
            total = count_zeros(chi)
            if not path:
                data[key] = locate(chi, total)
            confirm(chi, data[key], total)
            tables[q, m] = np.array([(a+b)/(2*SCALE) for a, b in data[key]])
            print("checked", key, len(tables[q, m]), flush=True)
    if output:
        with open(output, "x", encoding="ascii") as f:
            json.dump(data, f, sort_keys=True, separators=(",", ":"))
    print("all", len(tables), sum(map(len, tables.values())), flush=True)
    return tables



NODES, WEIGHTS = roots_hermitenorm(312)
WEIGHTS /= math.sqrt(2*math.pi)
SPAN = 136.


def gamma_part(c, sigma, logp=0., logqpi=0.):
    dx = sigma * NODES
    phase = np.exp(1j*dx*logp)
    integrand = (digamma(0.25 + 0.5j*(c+dx)).real + logqpi)*phase
    return np.dot(WEIGHTS, integrand)


def recover(rel, limits=(-25., 25.)):
    """Only differences enter. limits specifies a coarse height regime."""
    sigma = math.sqrt(128)
    def zero_sum(offset, width, logp=0.):
        d = rel - offset
        return np.exp(-0.5*(d/width)**2 + 1j*d*logp).sum()*math.sqrt(2*math.pi)/width
    observed = np.array([zero_sum(v, sigma).real for v in (-SPAN, SPAN)])

    def estimates(t):
        return observed - [gamma_part(t+v, sigma).real for v in (-SPAN, SPAN)]

    root = brentq(lambda t: np.diff(estimates(t))[0], *limits)
    q_est = math.pi*math.exp(estimates(root).mean())
    q = round(q_est)
    signals = {}
    for p, s in ((2, 16.), (3, 20.)):
        logp = math.log(p)
        c = root+SPAN
        main = gamma_part(c, s, logp, math.log(q/math.pi))
        val = (main-zero_sum(SPAN, s, logp))*np.exp(1j*c*logp)
        signals[p] = val*math.sqrt(p)/logp
    return q_est, root, signals


def char_error(q, m, values):
    chi = dirichlet_char(q, m)
    return max(abs(complex(chi(p))-v) for p, v in values.items())


def spec(gammas):
    rho = 0.5+1j*gammas
    return -np.sum(np.expm1(rho*math.log(1024))*np.exp(.3**2*rho**2/2)/rho)


def make_cards(tables):
    rng = np.random.default_rng(4407)
    cards = []
    for (q, m), values in tables.items():
        flip = bool(rng.integers(0, 2))
        idx = rng.permutation(len(values))
        truth = (-values if flip else values)[idx]
        label = pow(m, -1, q) if flip else m
        # A single distance row suffices here since every point is on the line.
        distances = truth - truth.min()
        anchor = int(np.argmin(abs(distances - 0.5*distances.max())))
        cards.append((distances - distances[anchor], (q, label, truth, anchor)))
    rng.shuffle(cards)
    return cards


def read_cards(tables):
    errors = []
    rec = {q: np.zeros(q-1) for q in Q_LIST}
    for rel, oracle in make_cards(tables):
        q_est, t, values = recover(rel)
        q = round(q_est)
        ranks = sorted((char_error(q, m, values), m) for m in range(1, q))
        (signal_error, m), (next_error, _) = ranks[:2]
        g = rel+t
        chi = dirichlet_char(q, m)
        value = spec(g)
        rec[q] += np.array([(complex(chi(a)).conjugate()*value).real/(q-1)
                            for a in range(1, q)])
        tq, tm, truth, anchor = oracle
        if (q, m) != (tq, tm):
            raise ArithmeticError("mislabelled card")
        errors.append([abs(q_est-q), abs(t-truth[anchor]), signal_error, next_error])
    errors = np.array(errors)
    print("blind tests", len(errors))
    print("max errors q, t, chi:", *[f"{x:.5g}" for x in errors.max(axis=0)[:3]])
    print("runner-up min:", f"{errors[:, 3].min():.5g}")
    return rec


def test_lags(tables, reconstructed):
    total = 0
    for q in Q_LIST:
        n = q-1
        F = np.zeros(n, dtype=complex)
        for label in range(2, q):
            F[label-1] = spec(tables[q, label])
        tw = np.array([[complex(dirichlet_char(q, m)(a)).conjugate()
                        for a in range(1, q)] for m in range(1, q)])
        direct = F@tw/n
        power = abs(direct)**2
        B = np.mean(abs(F)**2)
        err = np.max(abs(direct-reconstructed[q]))
        if err > 1e-5:
            raise ArithmeticError("reconstruction mismatch")
        generators = [m for m in range(1, q) if dirichlet_char(q, m).order() == n]
        norm_error = 0.
        min_sqrt = np.inf
        leading = int(np.argmax(power))
        M0 = max(2, n//2)
        for a in range(1, q):
            V = F * tw[:, a-1]
            ab = np.array([(a*b % q)-1 for b in range(1, q)])
            C = []
            for lag in range(1, q):
                ilag = np.array([(lag*m % q)-1 for m in range(1, q)])
                lhs = V[ilag] @ V.conjugate()/n
                rhs = power[ab] @ tw[lag-1].conjugate()
                norm_error = max(norm_error, abs(lhs-rhs))
                C.append(lhs)
            for delta in generators:
                for M in range(2, n+1):
                    P = sum(2*(M-j)*C[pow(delta, j, q)-1].real/M**2
                            for j in range(1, M))
                    kernel = abs(sum(tw[delta-1]**j for j in range(M))/M)**2
                    rhs = power[ab] @ kernel
                    norm_error = max(norm_error, abs(P+B/M-rhs))
                    if P+B/M < power[a-1]-1e-8:
                        raise ArithmeticError("Fejer lower bound")
                    if a-1 == leading and M == M0:
                        min_sqrt = min(min_sqrt, math.sqrt(max(P, 0)))
                    total += 1
        if norm_error > 1e-8:
            raise ArithmeticError("normalization mismatch")
        print(f"q={q:2d} err={err:.3e} max={abs(direct[leading]):.6f} "
              f"M={M0} D={min_sqrt:.6f} Fejer={norm_error:.3e}")
    print("lag tests", total)


def zeta_sample():
    # Only the distances within an interval far above 0, in a coarse search range.
    zeros = acb.zeta_zeros(10000, 800)
    a = np.array([float(z.imag) for z in zeros])
    t = a[len(a)//2]
    if min(t-a[0], a[-1]-t) < T:
        raise ArithmeticError("not enough zeta ordinates")
    rel = (a-t)[abs(a-t) <= T]
    q, t0, values = recover(rel, (2000., 50000.))
    err = max(abs(v-1) for v in values.values())
    if round(q) != 1 or max(abs(t0-t), err) > 1e-4:
        raise ArithmeticError("zeta test")
    print(f"zeta n={len(rel)} t={t:.5f} qerr={abs(q-1):.3e} "
          f"terr={abs(t0-t):.3e} prime_err={err:.3e}")



def plane_test():
    """Geometry only: neither these points nor the perturbations are L-zeros."""
    rng = np.random.default_rng(13007)
    errs = []
    for thickness in (0., 1e-6, 1e-3, .45):
        t = rng.uniform(-230., 228., 90)
        b = rng.uniform(0., thickness, len(t))
        z = np.r_[t, t, t[0]]*1j + np.r_[b, -b, 0.]
        rng.shuffle(z)
        dist = abs(z[:, None]-z[None, :])
        u, v = np.unravel_index(dist.argmax(), dist.shape)
        k = ((z-z[u])/(z[v]-z[u])).imag
        w = abs(k).argmax()
        D = dist[[u, v, w]] + rng.uniform(-1e-12, 1e-12, (3, len(z)))
        diameter = D[0, v]
        a = (D[0]**2+diameter**2-D[1]**2)/(2*diameter)
        prod = (D[0]**2+D[0, w]**2-D[2]**2)*.5 - a*a[w]
        c = np.zeros_like(a) if prod[w] <= 2e-8 else prod/math.sqrt(prod[w])
        Y = np.array([a-a.mean(), c-c.mean()]).T
        v1, s, _ = np.linalg.svd(Y, full_matrices=False)
        yhat, xhat = (v1*s).T
        def signed_err(hat, real):
            return min(np.max(abs(hat-real)), np.max(abs(hat+real)))
        err = max(signed_err(yhat, z.imag-z.imag.mean()), signed_err(xhat, z.real))
        if err > 1e-5:
            raise ArithmeticError("distance geometry failed")
        errs.append(err)
    print("plane test", *(f"{v:.3e}" for v in errs))


def experiments(tables):
    plane_test()
    rec = read_cards(tables)
    test_lags(tables, rec)
    zeta_sample()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--read", help="read and recheck brackets")
    parser.add_argument("--save", help="write brackets to a new JSON file")
    args = parser.parse_args()
    experiments(build_tables(args.read, args.save))
