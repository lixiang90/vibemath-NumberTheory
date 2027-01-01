"""Two independent evaluations of finite slot differences.

Left: a permutation expansion of the graph RR polynomial at all cube corners.
Right: prune leaves and transport an ordered S3 motion round each unique loop.
Exponential weights use 4^t. The group algebra supplies the trace of two
regular copies. No appeal to a continuum realization or to positivity.
"""

from functools import cache
from itertools import permutations
from math import prod
from random import Random

from verify_places import mul, inv


@cache
def structures(n):
    out = []
    for image in permutations(range(n)):
        used, cycles, singles = set(), [], []
        for i in range(n):
            if i in used:
                continue
            if i == image[i]:
                singles.append(i)
                continue
            j, route = i, []
            while j not in used:
                used.add(j)
                route.append((j,image[j]))
                j = image[j]
            cycles.append(tuple(route))
        out.append((tuple(singles),tuple(cycles)))
    return out


def polynomial(n, widths, seams, vertices):
    # Build the weights before restricting to vertices. Edges reaching
    # deleted vertices still affect the adjusted widths of the others.
    w = list(widths)
    matrices = {}
    for i,j,g,t,c in seams:
        if j is None:
            w[i] += c
            continue
        w[i] += c
        w[j] += c * 4**t
        for a,b,h in ((i,j,g),(j,i,inv[g])):
            row = matrices.setdefault((a,b),{})
            row[h] = row.get(h,0) + c*2**t

    @cache
    def oriented(path):
        # Row x of A(h) is sent to x*h. Keep the row starting at the identity.
        route = [(vertices[i],vertices[j]) for i,j in path]
        if any(pair not in matrices for pair in route):
            return 0
        vec = [1,0,0,0,0,0]
        for pair in route:
            new = [0]*6
            for g,u in enumerate(vec):
                for h,v in matrices[pair].items():
                    new[mul[g][h]] += u*v
            vec = new
        # Every permutation cycle has -Trace/2. A long cycle occurs twice.
        return -6 * vec[0]

    return sum(prod(w[vertices[i]] for i in singles)*prod(oriented(p) for p in cycles)
               for singles,cycles in structures(len(vertices)))


def delta(n,widths,base,cuts):
    ans = 0
    for flags in range(1<<len(cuts)):
        bag = base+[e for k,e in enumerate(cuts) if (flags>>k)&1]
        s = (-1)**(len(cuts)-flags.bit_count())
        ans += s*polynomial(n,widths,bag,tuple(range(n)))
    return ans


def prune(cuts):
    # All tested components here are meant to be top dimensional.
    # A vertex with a unique incident condition forces that condition.
    adj = {}
    for k,(i,j,*_) in enumerate(cuts):
        for x in (i,j):
            if x is not None:
                adj.setdefault(x,set()).add(k)
    if len(cuts) != len(adj):
        return 0
    weight = 1
    while True:
        if any(not v for v in adj.values()):
            return 0
        leaf = next((x for x,v in adj.items() if len(v)==1),None)
        if leaf is None:
            break
        k, = adj.pop(leaf)
        i,j,h,t,c = cuts[k]
        weight *= c if i==leaf else c*4**t
        parent = j if i==leaf else i
        if parent is not None:
            adj[parent].remove(k)

    if any(len(v)!=2 for v in adj.values()):
        return 0
    while adj:
        x = begin = min(adj)
        a = b = s = 1
        ordered = 0
        while True:
            k = min(adj[x])
            i,j,h,t,c = cuts[k]
            nx = j if i==x else i
            assert nx is not None
            a *= c if i==x else c*4**t
            b *= c*4**t if i==x else c
            s *= c*2**t
            ordered = mul[ordered][h if i==x else inv[h]]
            adj[x].remove(k)
            adj[nx].remove(k)
            if not adj[x]:
                del adj[x]
            x = nx
            if x == begin:
                assert not adj[x]
                del adj[x]
                break
        weight *= a+b-12*s*(ordered==0)
    return weight


def run():
    rng = Random(845351)

    def atom(i,j):
        return (i,j,rng.randrange(6),rng.randrange(3),rng.choice([-2,-1,1,3]))

    def randomcut(size):
        if size==1 or not rng.randrange(4):
            return atom(rng.randrange(size),None)
        return atom(*rng.sample(range(size),2))

    checks = zeros = spanning = excess = 0
    for n in range(2,7):
        for turn in range(250 if n<=4 else (55 if n==5 else 13)):
            base = [randomcut(n) for _ in range(n+2)]
            w = [rng.randrange(-7,8) for _ in range(n)]
            size = n if turn%4!=3 else rng.randint(1,n-1)
            if turn%3==0 or size==1:
                cuts = [randomcut(size) for _ in range(size)]
            elif turn%3==1:
                cuts = [atom(i,(i+1)%size) for i in range(size)]
            else:
                cuts = [atom(i,rng.randrange(i)) for i in range(1,size)]
                cuts.append(randomcut(size))
            result = delta(n,w,base,cuts)
            expected = prune(cuts)*polynomial(n,w,base,tuple(range(size,n)))
            assert result==expected, (result,expected,cuts)
            checks += 1
            zeros += result==0
            spanning += size==n
            if size<n:
                # Extra constraint on a saturated component cancels the Euler value.
                assert delta(n,w,base,cuts+[randomcut(size)])==0
                excess += 1
    # Reversing the order without inverting labels can change the trace.
    h = mul[1][2]
    left = [(0,1,1,0,1),(1,2,2,0,1),(2,0,inv[h],0,1)]
    right = [(0,1,2,0,1),(1,2,1,0,1),(2,0,inv[h],0,1)]
    assert [delta(3,[0]*3,[],cuts) for cuts in (left,right)]==[-10,2]
    print("RR corner differences",checks,"spanning",spanning,"zero values",zeros,
          "additional excess cancellations",excess)
    print("Ordered and swapped noncommuting triangles",prune(left),prune(right))


if __name__ == "__main__":
    run()
