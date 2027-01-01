"""Exact finite checks for phase-places.md. No external packages or floating point."""
from collections import Counter
from itertools import combinations, permutations, product

ROOTS = ((1, 0), (0, 1), (-1, 0), (0, -1))


def all_cycles(size):
    """A simple cycle is encoded by its two halves of alternating edges."""
    cycles = {}
    for k in range(2, size + 1):
        for rows in combinations(range(size), k):
            for tail in permutations(rows[1:]):
                r = rows[:1] + tail
                for c in permutations(range(size), k):
                    first = tuple(size * i + j for i, j in zip(r, c))
                    second = tuple(size * i + j for i, j in zip(r[1:] + r[:1], c))
                    mask = sum(1 << e for e in first + second)
                    legs = sum(1 << i for i in rows) + sum(1 << (size + j) for j in c)
                    cycles[mask] = (legs, (-1) ** (k - 1), first, second)
    return cycles


def matchings(size):
    """(row and column mask, edge mask, sign, edge indices) for every square minor."""
    for k in range(1, size + 1):
        for rows in combinations(range(size), k):
            for cols in permutations(range(size), k):
                edges = tuple(size * i + j for i, j in zip(rows, cols))
                legs = sum(1 << i for i in rows) + sum(1 << (size + j) for j in cols)
                sign = (-1) ** sum(x > y for x, y in combinations(cols, 2))
                yield legs, sum(1 << e for e in edges), sign, edges


def extra_edges(size, support):
    parent = list(range(2 * size))

    def root(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for e in range(size * size):
        if support >> e & 1:
            i, j = divmod(e, size)
            a, b = root(i), root(size + j)
            if a == b:
                yield e
            else:
                parent[b] = a


def gaussian_order(x, y):
    # Exponent of (2+i). A zero has valuation infinity.
    if (x, y) == (0, 0):
        return None
    t = 0
    while (2*x + y) % 5 == (2*y - x) % 5 == 0:
        x, y = (2*x + y) // 5, (2*y - x) // 5
        t += 1
    return t


def odd_theta_masks(size):
    """Independent construction by three disjoint paths from one row to one column."""
    def paths(start, end, visited, edges):
        if start == end:
            yield visited ^ (1 << end), edges
            return
        leg = range(size, 2 * size) if start < size else range(size)
        for nxt in leg:
            if visited >> nxt & 1:
                continue
            a, b = sorted((start, nxt))
            yield from paths(nxt, end, visited | (1 << nxt),
                             edges | (1 << (size * a + b - size)))

    for i in range(size):
        for j in range(size, 2 * size):
            for a, b, c in combinations(paths(i, j, 1 << i, 0), 3):
                if a[0] & b[0] == a[0] & c[0] == b[0] & c[0] == 1 << i:
                    yield a[1] | b[1] | c[1]


def upward_closure(size, witnesses):
    bad = bytearray(1 << (size * size))
    for support in witnesses:
        bad[support] = 1
    for bit in (1 << e for e in range(size * size)):
        for mask in range(len(bad)):
            if mask & bit:
                bad[mask] |= bad[mask ^ bit]
    return bad


def collision_masks(size, cycles):
    # If two alternating cycles touch, their common vertices must
    # all be matched in the same way. This also suffices on their union.
    records = []
    for cmask, (legs, _, first, second) in cycles.items():
        for half in (first, second):
            records.append((cmask, legs, sum(1 << e for e in half)))
    for (c, s, m), (d, t, n) in combinations(records, 2):
        if c != d and s & t and (s & t).bit_count() == 2 * (m & n).bit_count():
            yield c | d


def test_topology(size):
    cycles = all_cycles(size)
    by_paths = upward_closure(size, odd_theta_masks(size))
    by_matching = upward_closure(size, collision_masks(size, cycles))
    assert by_paths == by_matching
    print(f"K({size},{size}) supports={len(by_paths)} cycles={len(cycles)} "
          f"without odd theta={by_paths.count(0)} with odd theta={sum(by_paths)}")
    return cycles, by_paths


def test_phases(size, cycles, by_paths):
    """All supports, all gauge classes, all minors. Compare (3) with Gaussian determinants."""
    assert size <= 3  # at most one long cycle in a cover of any minor
    all_matchings = list(matchings(size))
    failures, counts = [], Counter()
    for support in range(len(by_paths)):
        cand = [v for mask, v in cycles.items() if mask & support == mask]
        minors = [(s, sign, row) for s, mask, sign, row in all_matchings
                  if mask & support == mask]
        # Common single edges in (3) fill the complement of the cycle.
        plain = Counter(s for s, _, _ in minors)
        fill = dict(plain)
        fill[0] = 1
        chords = tuple(extra_edges(size, support))
        answers = {}
        ambiguous = False
        for assignment in product(range(4), repeat=len(chords)):
            phase = [0] * (size * size)
            for e, a in zip(chords, assignment):
                phase[e] = a
            det = {s: (0, 0) for s in plain}
            for s, sign, row in minors:
                x, y = det[s]
                u, v = ROOTS[sum(phase[e] for e in row) % 4]
                det[s] = x + sign * u, y + sign * v
            traces = []
            squared = dict(plain)
            for legs, sign, first, second in cand:
                h = sum(phase[e] for e in first) - sum(phase[e] for e in second)
                r = 2 * ROOTS[h % 4][0]
                traces.append(r)
                for s in squared:
                    if s & legs == legs:
                        squared[s] += sign * r * fill.get(s ^ legs, 0)
            assert all(x*x + y*y == squared[s] for s, (x, y) in det.items())
            orders = tuple(gaussian_order(x, y) for x, y in det.values())
            if answers.setdefault(tuple(traces), orders) != orders:
                ambiguous = True
            counts['classes'] += 1
            counts['matched minors'] += len(det)
            counts['traces'] += len(traces)
        if ambiguous:
            failures.append(support)
    # Need witnesses on subgraphs, not necessarily on exact supports.
    assert upward_closure(size, failures) == by_paths
    assert gaussian_order(2, 1) == 1 and gaussian_order(2, -1) == 0
    print(f"exact ambiguous supports={len(failures)}", dict(counts))


def test_shift():
    # cos(2*pi*k/(4*m)) is determined by the residue up to sign.
    for m in range(3, 1025):
        phases = {min(4*j + 1, 4*m - 4*j - 1) for j in range(m)}
        assert len(phases) == m
    print("injective shifted real traces for all 3 <= m <= 1024")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    test_shift()
    test_phases(3, *test_topology(3))
    test_topology(4)
