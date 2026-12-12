"""Independent standard-library replay of the W=1 small-weighted-base cover.

No imports from the discovery generator or factorization engine. Full factor
products, complete alternative-B covers, ordinary rows, T exclusions and exact
untruncated mixed bounds are checked anew.
"""
from collections import Counter
from fractions import Fraction as F
from math import isqrt, prod
from pathlib import Path
import json

from verify_opn_branch_sieve import prime64, h, v
from verify_remaining_k4 import replay, mixed
from verify_opn_analytic import small_primes
from verify_opn_mixed_lattice import verify_mass_certificate
from verify_configuration_i_closure import proper_power

ROOT = Path(__file__).resolve().parent


def phi(p):
    return p*p+p+1


def order(p, r):
    assert p % r
    return next(d for d in range(1, r) if pow(p, d, r) == 1)


def verify_uniform(data):
    L, M = data["ordinary_start"], data["ordinary_start"]
    assert L == 3411 and data["path_length_upper"] == 3
    steps = []
    for _ in range(3):
        M = phi(M)
        steps.append(M)
    assert steps == data["iterates"] and M == data["first_high_upper"] < 2**94
    a = isqrt(M)
    mass = F(a*a, (a*a-2)*(a-1)**2)
    upper = F(1331, 675)*F(83, 82)*F(M, M-1)**2*F(L, L-1)**7/(1-mass)
    assert F(*data["mass"]) == mass and F(*data["upper"]) == upper < 2
    roots = [r for r in range(11) if sum(r**j for j in range(5)) % 11 == 0]
    assert roots == [3, 4, 5, 9]
    modulus = 11
    assert data["hensel_level"] == 28
    for k in range(2, 29):
        roots = sorted(r+t*modulus for r in roots for t in range(11)
                       if sum((r+t*modulus)**j for j in range(5)) % (11*modulus) == 0)
        modulus *= 11
        assert len(roots) == 4
    assert roots == data["hensel_roots"] and min(roots) > M
    assert data["first_high_Phi5_unit_upper"] == 27
    return {"first_high_upper": M, "first_high_bits": 94,
            "growth_upper_decimal": float(upper), "first_high_Phi5_unit_upper": 27}


class Checker:
    def __init__(self, data):
        self.data = data
        self.factorizations = {}
        for raw, rec in data["factorizations"].items():
            n = int(raw)
            fs = {int(p): int(e) for p, e in rec.items()}
            assert n >= 1 and all(e >= 1 and p < 2**64 and prime64(p) for p, e in fs.items())
            assert prod(p**e for p, e in fs.items()) == n
            self.factorizations[n] = fs
        self.kernels = {}
        for raw, rec in data["prime_power_kernels"].items():
            n, B, e = int(raw), rec["base"], rec["exponent"]
            assert n > 1 and B > 1 and e >= 1 and B**e == n and not proper_power(B)
            self.kernels[n] = B
        self.rows = data["ordinary_rows"]
        self.cache = {}
        self.rules = Counter()
        self.checked_rows = 0
        self.checked_cases = 0
        self.rejected_T_count = 0
        self.mass_cache = {}

    def factors(self, n):
        assert n in self.factorizations
        return set(self.factorizations[n])

    def strip_all(self, n, support):
        for r in support:
            while n % r == 0:
                n //= r
        return n

    @staticmethod
    def eligible_ordinary(A, fixed):
        return len(fixed) <= 2 and all(p >= 73 and p % 3 == 1 and p != A for p in fixed)

    def expected_cover(self, A):
        first = self.factors(phi(A)//3)
        if any(p < 73 for p in first):
            return min(p for p in first if p < 73), []
        expected = set()

        def admit(B, fixed):
            if B != A and B not in fixed and self.eligible_ordinary(A, fixed):
                expected.add((B, tuple(sorted(fixed))))

        def force_remaining_high(fixed):
            if not self.eligible_ordinary(A, fixed):
                return
            assert len(fixed) == 2
            for p in sorted(fixed):
                rem = self.strip_all(phi(p), {3, A, *fixed})
                if rem != 1:
                    assert rem in self.kernels
                    admit(self.kernels[rem], fixed)
                    return
            raise AssertionError("missing unbounded-other-high alternative")

        for B in first:
            admit(B, first-{B})
        if self.eligible_ordinary(A, first):
            if len(first) == 2:
                force_remaining_high(first)
            elif len(first) == 1:
                P, = first
                rest = self.strip_all(phi(P), {3, A})
                second = self.factors(rest)
                assert second
                for B in second:
                    admit(B, {P}|(second-{B}))
                all_ordinary = {P}|second
                if self.eligible_ordinary(A, all_ordinary):
                    force_remaining_high(all_ordinary)
        return None, sorted(expected)

    def row_rejected(self, wire, receivers):
        assert isinstance(wire, int) and 0 <= wire < len(self.rows)
        key = wire, tuple(sorted(receivers))
        if key not in self.cache:
            row = self.rows[wire]
            if row.get("unresolved"):
                assert row == {"p": row["p"], "unresolved": True}
                self.cache[key] = False
            else:
                self.cache[key] = replay(row, receivers, limit=2)[0]
        self.checked_rows += 1
        return self.cache[key]

    @staticmethod
    def source11_upper(p, weighted=False):
        d = order(p, 11)
        if d not in (1, 5):
            return 0
        if d == 1:
            return 2 if weighted else 43
        return v(sum(p**j for j in range(5)), 11)+(0 if weighted else 43)

    def reject_T(self, A, B, T, proof, low):
        rule = proof["rule"]
        if rule == "T_lower_abundance":
            assert low*h(T, 4) >= 2
        elif rule == "T_no_input":
            orders = [order(p, T) for p in (11, A, B)]
            assert orders == proof["orders"] and all(d % 2 == 0 for d in orders)
        elif rule == "T_eleven_capacity":
            bound = 2+self.source11_upper(A, True)+self.source11_upper(B)+self.source11_upper(T)
            assert proof["upper"] == bound < 4
        else:
            raise AssertionError("unproved small-T exclusion")
        self.rejected_T_count += 1

    def verify_case(self, A, case):
        self.checked_cases += 1
        B, fixed, proof = case["B"], set(case["ordinary"]), case["proof"]
        rule = proof["rule"]
        self.rules[rule] += 1
        if rule == "invalid_high_base":
            assert B < 73 or B % 3 != 1
            return True
        if rule == "composite_conditional_receiver":
            assert B < 2**64 and not prime64(B)
            return True
        assert B >= 73 and B % 3 == 1 and A != B and B not in fixed
        assert all(prime64(p) and p >= 73 and p % 3 == 1 for p in fixed)
        loads = {q: v(phi(A), q)+sum(v(phi(p), q) for p in fixed) for q in fixed}
        if rule == "known_ordinary_overload":
            assert {int(p): e for p, e in proof["loads"].items()} == loads
            assert any(e > 2 for e in loads.values())
            return True
        preload = max(1, sum(loads.values()))
        if rule == "ordinary_total_overload":
            assert proof["preload"] == preload > 4
            return True
        assert all(e <= 2 for e in loads.values()) and preload <= 4
        if rule == "forced_ordinary_rejected":
            row = self.rows[proof["row"]]
            assert row["p"] in fixed and self.row_rejected(proof["row"], {A, B})
            return True
        low = h(3, 4)*h(5, 1)*h(11, 4)*h(A, 14)*h(B, 4)*prod(h(p, 2) for p in fixed)
        if rule == "known_component_abundance":
            assert F(*proof["lower"]) == low >= 2
            return True
        assert low < 2 and rule in ("mixed_upper", "open")
        count = 8-preload
        assert proof["preload"] == preload and proof["nonmixed_upper"] == count
        assert {int(p): e for p, e in proof["ordinary_loads"].items()} == loads
        start = max(83, int(low/(2-low))+1)
        T = proof["T_lower"]
        assert proof["T_start"] == start and T >= start and prime64(T) and T % 3 == 2
        assert proof["skipped_T_upper"] == (start-1 if start > 83 else None)
        if start > 83:
            # h(t^4)=1+t^-1+...+t^-4 decreases for real t>1, so this exact
            # bound covers every integer (and hence prime) 83<=T<start.
            assert low*h(start-1, 4) >= 2
        rejected = proof["rejected_T"]
        assert [z["T"] for z in rejected] == [q for q in small_primes(start, T) if q % 3 == 2]
        for rec in rejected:
            self.reject_T(A, B, rec["T"], rec, low)
        cut = proof["cut"]
        assert cut >= 73
        wires = proof["rows"]
        assert [self.rows[i]["p"] for i in wires] == [p for p in small_primes(73, cut) if p not in {A, B}]
        allowed = [self.rows[i]["p"] for i in wires if not self.row_rejected(i, {A, B})]
        assert proof["allowed"] == allowed
        slots = count-len(fixed)
        assert slots >= 0
        selected = [p for p in allowed if p not in fixed and not mixed(p, A, B)][:slots]
        assert selected == proof["selected"]
        mc = proof["mass_certificate"]
        assert (mc["A"], mc["B"]) == tuple(sorted((A, B)))
        mass_key = json.dumps(mc, sort_keys=True, separators=(",", ":"))
        if mass_key not in self.mass_cache:
            self.mass_cache[mass_key] = verify_mass_certificate(mc)
        mass = self.mass_cache[mass_key]
        finite = F(1331, 675)*F(A, A-1)*F(B, B-1)*F(T, T-1)
        finite *= prod(h(p, 2) for p in fixed|set(selected))*F(cut, cut-1)**(slots-len(selected))
        upper = finite/(1-mass)
        assert F(*proof["finite_upper"]) == finite and F(*proof["upper"]) == upper
        assert (rule == "mixed_upper") == (upper < 2)
        return upper < 2


def verify(data):
    assert data["model"] == "t=4,q^alpha=5,K=5,m=2,W=1"
    assert data["unknown_exponent_ceiling"] is None and data["mixed_index_truncation"] is None
    assert data["entire_W1_excluded"] is False and data["weighted_A_bound"] == 1000
    uniform = verify_uniform(data["uniform_bound"])
    # Model-level small-support reduction, repeated here as exact arithmetic.
    assert h(3, 4)*h(5, 1)*h(7, 2) > 2 and phi(11) == 7*19
    assert sum(3**j for j in range(5)) == 11**2
    low = h(3, 4)*h(5, 1)*h(11, 4)
    assert all(low*h(p, 2) > 2 for p in small_primes(7, 73) if p != 11)
    checker = Checker(data)
    expected_A = [p for p in small_primes(73, 1000) if p % 3 == 1]
    assert [r["A"] for r in data["records"]] == expected_A
    closed, opened = [], []
    for rec in data["records"]:
        A = rec["A"]
        absent, candidates = checker.expected_cover(A)
        if absent is not None:
            assert rec["direct_absent"] == absent and not rec["cases"]
            actual = True
        else:
            assert "direct_absent" not in rec
            assert [(c["B"], tuple(c["ordinary"])) for c in rec["cases"]] == candidates
            results = [checker.verify_case(A, c) for c in rec["cases"]]
            actual = all(results)
        assert rec["closed"] == actual
        (closed if actual else opened).append(A)
    return {"verified": True, "scope": data["model"], "uniform_bound": uniform,
            "weighted_A_below": 1000, "closed_A": closed, "open_A": opened,
            "closed_A_count": len(closed), "other_high_cases": checker.checked_cases,
            "ordinary_rows_unique": len(checker.rows), "ordinary_row_replays": checker.checked_rows,
            "rejected_small_T": checker.rejected_T_count, "rule_counts": dict(checker.rules),
            "entire_A_below_1000_excluded": not opened,
            "entire_W1_excluded": False, "unknown_exponent_ceiling": None,
            "mixed_index_truncation": None}


if __name__ == "__main__":
    data = json.loads((ROOT/"research_round_20261024d_coverage_certificates.json").read_text(encoding="utf8"))
    result = verify(data)
    (ROOT/"research_round_20261024d_coverage_verified.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf8")
    print(json.dumps({k: z for k, z in result.items() if k not in ("closed_A", "open_A")}, indent=2))
