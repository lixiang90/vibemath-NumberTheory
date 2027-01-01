"""Cut all internal edges of small labelled graphs, one Tate term at a time.

Combinatorial regression for marked-powers.md, Lemma 2. The analytic
content of forgetting a position and the finite infinity orbit are inputs.
A surviving infinity tree is resolved into independent external points.
"""
from itertools import combinations, combinations_with_replacement, product
from collections import Counter


def components(vs, edges):
    remain = set(vs)
    while remain:
        part = {remain.pop()}
        done = False
        while not done:
            before = len(part)
            for x, y in edges:
                if x in part or y in part:
                    part.update((x, y))
            done = len(part) == before
        remain.difference_update(part)
        yield part


def residue_count(n, keep, marks, external, root):
    """Prune bare leaves as vertices, independently of the bound in Lemma 2."""
    total = 0
    vs = list(range(n))
    if root:
        vs.append(n)
    for block in components(vs, keep):
        links = [(i, j) for i, j in keep if i in block]
        genus = len(links)+1-len(block)
        infinity = sum(marks[v] for v in block)
        anchor = int(n in block)
        leaves = sum(external[v] for v in block)
        if infinity+anchor+genus > 1:
            return None
        if infinity:
            total += leaves
            continue
        if not genus and not anchor and leaves < 2:
            return None
        if not leaves:
            continue
        # The non-horizontal original root is a protected degree-one leaf.
        if anchor:
            total += 1
        alive = block.copy()
        while True:
            val = {i: external[i] for i in alive}
            for i, j in links:
                if i in alive and j in alive:
                    val[i] += 1
                    val[j] += 1
            drop = {i for i in alive if i != n and val[i] < 2}
            if not drop:
                break
            alive -= drop
        total += sum(val[i] >= 3 for i in alive if i != n)
    return total


def graphs(n):
    all_edges = list(combinations(range(n), 2))
    for genus in (0, 1):
        for edges in combinations_with_replacement(all_edges, n-1+genus):
            if len(list(components(range(n), edges))) != 1:
                continue
            # Include a direct attachment of an original anchor to each tree.
            for root in ([None] if genus else [None]+list(range(n))):
                links = list(edges)
                if root is not None:
                    links.append((root, n))
                val = Counter(i for e in links for i in e)
                choices = [range(max(2-val[i], 0), min(4-val[i], 2)+1) for i in range(n)]
                for ends in product(*choices):
                    if not sum(ends):
                        continue
                    cost = int(root is not None)+sum(val[i]+ends[i] >= 3 for i in range(n))
                    yield links, root is not None, ends+(0,), cost


def run():
    examples, tested, surviving = 0, 0, 0
    for n in range(1, 5):
        for links, root, ends, cost in graphs(n):
            examples += 1
            for cut in product((-1, 0, 1), repeat=len(links)):
                if not any(cut):
                    continue
                tested += 1
                keep = []
                marks = [0]*(n+1)
                for (i, j), code in zip(links, cut):
                    if code == 0:
                        keep.append((i, j))
                    else:
                        # The other end bears the unit, removed in residual valencies.
                        marks[i if code > 0 else j] += 1
                actual = residue_count(n, keep, marks, ends, root)
                if actual is not None:
                    surviving += 1
                    assert actual >= cost, (links, cut, ends, actual, cost)
    return examples, tested, surviving


if __name__ == "__main__":
    g, t, s = run()
    print(f"OK: {g} labelled graphs, {t} cut assignments,"
          f" {s} potentially surviving terms preserve the count")
