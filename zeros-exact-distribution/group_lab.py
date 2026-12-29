"""Whole-group checks for the sampling identities. Requires numpy.
Use the elementary cyclic decomposition of unit groups. Tuples add.
"""
from itertools import product
from math import gcd, lcm, prod
import numpy as np


def check(q, shape, J):
    g, r, d = prod(shape), len(shape), len(shape)+2
    assert g == sum(gcd(j, q) == 1 for j in range(q))
    G = np.array(list(product(*(range(k) for k in shape))))
    idx = np.arange(g)
    add = np.ravel_multi_index(((G[:, None]+G) % shape).transpose(2, 0, 1), shape)
    neg = np.ravel_multi_index((-G % shape).T, shape)
    order = [lcm(*(m//gcd(m, int(a)) for a, m in zip(b, shape))) for b in G]
    chi = np.exp(2j*np.pi*(G/shape) @ G.T)
    f = (idx*7+2) % 11-5 + 1j*((idx*5+1) % 7-3)
    F = f @ chi.conj()/g
    B = np.mean(abs(f)**2)
    assert abs(np.sum(abs(F)**2)-B) < 1e-10
    # For fixed a, verify C using the two independent ways of summing.
    C = np.mean(f[add]*f.conj(), axis=1)[:, None]*chi.conj()
    err_c = np.max(abs(C-chi @ abs(F[add])**2))
    # Exact rational collision probabilities.
    num = []
    for m in order:
        h, t = divmod(J, m)
        u = sum((i-j) % m == 0 for i in range(J) for j in range(J))
        assert u == (m-t)*h*h+t*(h+1)**2
        num.append(u)
    assert num[0] == J*J
    expected = abs(F[add[:, 1:]])**2 @ (np.array(num[1:])/J**2)**d
    upper = B/J**d + 3*2**r*(5/8)**d*max(abs(F))**2
    assert max(expected) <= upper+1e-10
    # Sum over all g**d sets of directions. Build actual sample multiplicities
    # by iterated translations. Independent origin averaging by matrix products.
    w = np.zeros((1, g), np.int64)
    w[0, 0] = 1
    copies = np.array([np.ravel_multi_index(((j*G)%shape).T, shape)
                       for j in range(J)])
    for _ in range(d):
        old = w
        w = sum(old[:, add[h]] for h in copies).reshape((-1, g))
    assert np.all(w.sum(axis=1) == J**d)
    freq = w.T @ w / (g**d*J**(2*d))
    empirical = []
    for a in idx:
        V = f[add]*chi[add, a].conj()-F[a]
        empirical.append(np.sum(freq*(V.conj().T @ V)).real/g)
    err_v = np.max(abs(empirical-expected))
    assert err_c < 1e-10 and err_v < 1e-10
    print("unit", q, shape, J, "samples", g**(d+1), "errors", err_c, err_v)
    return g**(d+1)


def relation_test():
    # Take G = C_32 x C_24 as an abstract group.
    # Choose a small forbidden subgroup which contains 0.
    shape, J, d, k = (32, 24), 2, 4, 1
    rng = np.random.default_rng(499)
    pos = np.array(list(product(range(J), repeat=d)))
    diff = np.unique((pos[:, None]-pos).reshape((-1, d)), axis=0)
    diff = diff[np.any(diff, axis=1)]
    B = {(0, 0), (16, 0)}
    ok, mx = 0, 0
    for _ in range(1000):
        theta = rng.integers(shape)
        dirs = rng.integers(shape, size=(d, 2))
        chars = (theta+pos @ dirs) % shape
        by_diff = set(map(tuple, diff @ dirs % shape))
        direct = set(map(tuple, ((chars[:, None]-chars) % shape)[~np.eye(J**d, dtype=bool)]))
        assert direct == by_diff
        bad = False
        for u, v in product(range(-k, k+1), repeat=2):
            if not u and not v:
                continue
            pairs = (u*chars[:, None]+v*chars) % shape
            pairs = pairs[~np.eye(J**d, dtype=bool)]
            bad = bad or bool(set(map(tuple, pairs)) & B)
            if bad:
                break
        if not bad:
            ok += 1
            assert (0, 0) not in direct
            mx = max(mx, len(direct))
    assert ok > 0 and mx <= (2*J-1)**d-1
    print("accepted", ok, "of 1000", "max ratios", mx, "naive", J**d*(J**d-1))


if __name__ == "__main__":
    print("total", sum(check(q, sh, J) for q, sh in (
        (8, (2, 2)), (15, (2, 4)), (16, (2, 4)), (21, (2, 6)),
        (24, (2, 2, 2)), (35, (4, 6))) for J in (2, 3, 5)))
    relation_test()
