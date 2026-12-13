"""Exact checks on the killed 4D cube of side two. Requires SymPy."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
from sympy import Matrix, eye, ones

# Number vertices by four bits. One step has 8 directions, 4 lead to a sink.
N = 16
V = range(N)
P = Matrix(N, N, lambda i, j: int((int(i) ^ int(j)).bit_count() == 1)) / 8
G = (eye(N) - P).inv()
neighbors = [[x ^ (1 << i) for i in range(4)] for x in V]
def step(f, z):
    return (4 + sum(f[y] for y in neighbors[z])) / 8

def factors(K, p):
    h = G[:, list(K)] * G.extract(K, K).inv() * ones(len(K), 1)
    b = [1 - Q(t) for t in h]
    w = [(b[z] - (1 - p)*step(b, z))/p for z in V]
    assert all(0 <= a <= 1 for a in b)
    # Check both conditional update identities and all possible arrival types.
    for z in V:
        assert b[z] == p*w[z] + (1 - p)*step(b, z)
        assert b[z]**2 == b[z]*step(b, z) == b[z]*w[z]
        assert (b[z] == 0) == (z in K)
        if z not in K:
            assert w[z] == b[z]
    assert sum(b)/N == 1 - sum(Q(t) for t in h)/N
    return b, w

def products(w):
    vals = [Q(1)]
    for v in w:
        vals.extend([x*v for x in vals])
    return vals

if __name__ == "__main__":
    for p in (Q(1, 3), Q(1, 2), Q(2, 3)):
        data = {K: factors(K, p) for k in (1, 2) for K in combinations(V, k)}
        x, y = 0, 15
        bx, wx = data[(x,)]
        by, wy = data[(y,)]
        bxy, wxy = data[(x, y)]
        assert all(bxy[i] <= min(bx[i], by[i]) for i in V)
        assert all(bxy[i] >= bx[i]+by[i]-1 for i in V)
        # Deterministic product comparison on all stable configurations.
        diff = sum(abs(a*b-c) for a, b, c in zip(wx, wy, wxy))
        B = max(Q(1), (1-p)/p)
        err = max(abs(a*b-c) for a,b,c in zip(products(wx), products(wy), products(wxy)))
        assert 0 < err <= B**2 * diff
        # The two-set eigenvalue is generally different from a product.
        assert sum(bxy)/N != (sum(bx)/N)*(sum(by)/N)
        print("p", p, "targets", len(data), "stable states", 2**N,
              "eigenvalue", sum(bx)/N, "max pair error", err, "PASS")
