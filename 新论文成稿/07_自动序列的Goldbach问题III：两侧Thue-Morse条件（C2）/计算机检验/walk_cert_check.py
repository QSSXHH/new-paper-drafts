# INDEPENDENT re-implementation of the U^2-walk certificates (walk_cert.py) and of the m-free pair property.
#   Differences from u2walk.py / walk_cert.py: states are encoded as integers; the walk matrices are built explicitly and block
#   products are computed by dense matrix multiplication; entries live in Z[x]/(Phi_m(x)) (coefficient lists of length phi(m));
#   |z|^2 is computed as the norm z * conj(z) in that ring (conj: x -> x^(m-1)), which for m = 3, 4 must reduce to an integer;
#   the pair property is checked by brute-force enumeration of all 8^L input words (no dynamic programming).
import itertools, math, sys
from fractions import Fraction

CORNERS = [(0, 0), (0, 1), (1, 0), (1, 1)]
SIGNS = [1, -1, -1, 1]
CYCLO = {3: [1, 1, 1], 4: [1, 0, 1]}          # Phi_m coefficients, low degree first: x^2+x+1, x^2+1

def enc(a, b):                                  # a: 4 carries (a_11 in 0..2), b: 4 carries in 0..1
    v = 0
    for t in a: v = v * 3 + t
    for t in b: v = v * 2 + t
    return v
def dec(v):
    b = []
    for _ in range(4): b.append(v % 2); v //= 2
    a = []
    for _ in range(4): a.append(v % 3); v //= 3
    return tuple(reversed(a)), tuple(reversed(b))

def move(v, x, h1, h2, d, g, g2, m):
    a, b = dec(v); na = []; nb = []; e = 0
    for k, (e1, e2) in enumerate(CORNERS):
        s1 = a[k] + x + e1 * h1 + e2 * h2
        y = s1 % 2; na.append(s1 // 2)
        s2 = b[k] + y + d
        z = s2 % 2; nb.append(s2 // 2)
        e += SIGNS[k] * (g * y - g2 * z)
    return enc(na, nb), e % m

def closure(g, g2, m):
    start = [enc((0, 0, 0, 0), bv) for bv in itertools.product((0, 1), repeat=4)]
    seen = list(start); pos = {v: i for i, v in enumerate(seen)}; i = 0
    while i < len(seen):
        v = seen[i]; i += 1
        for d in (0, 1):
            for x, h1, h2 in itertools.product((0, 1), repeat=3):
                w, _ = move(v, x, h1, h2, d, g, g2, m)
                if w not in pos: pos[w] = len(seen); seen.append(w)
    return seen, pos

# ring Z[x]/(Phi_m), elements as lists of length deg = len(cyclo)-1
def ring_reduce(p, m):
    c = CYCLO[m]; deg = len(c) - 1; p = list(p)
    for k in range(len(p) - 1, deg - 1, -1):
        t = p[k]
        if t:
            p[k] = 0
            for j in range(deg):           # x^k = x^(k-deg) * x^deg, x^deg = -(c_0 + ... + c_{deg-1} x^{deg-1})
                p[k - deg + j] -= t * c[j]
    return (p + [0] * deg)[:deg]
def mono(e, m): return ring_reduce([0] * e + [1], m)
def radd(p, q): return [a + b for a, b in zip(p, q)]
def rmul(p, q, m):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                if b: r[i + j] += a * b
    return ring_reduce(r, m)
def rconj(p, m):
    r = [0] * len(p)
    out = [0] * (m * len(p))
    for i, a in enumerate(p):
        out[(m - i) % m] += a                    # x^i -> x^(m-i)
    return ring_reduce(out, m)
def norm_int(p, m):
    n = rmul(p, rconj(p, m), m)
    assert all(t == 0 for t in n[1:]), ("norm not rational", n)
    return n[0]

def walk_matrix(states, pos, d, g, g2, m):
    n = len(states); deg = len(CYCLO[m]) - 1
    M = [dict() for _ in range(n)]
    for i, v in enumerate(states):
        for x, h1, h2 in itertools.product((0, 1), repeat=3):
            w, e = move(v, x, h1, h2, d, g, g2, m)
            j = pos[w]
            cur = M[i].get(j, [0] * deg)
            M[i][j] = radd(cur, mono(e, m))
    return M
def matmul(A, B, m):
    n = len(A); deg = len(CYCLO[m]) - 1; C = []
    for i in range(n):
        row = {}
        for k, a in A[i].items():
            for j, b in B[k].items():
                prod = rmul(a, b, m)
                row[j] = radd(row.get(j, [0] * deg), prod)
        C.append(row)
    return C
def block_bound(states, Ms, word, m):
    P = Ms[word[0]]
    for dg in word[1:]: P = matmul(P, Ms[dg], m)
    worst = 0
    for row in P:
        tot = 0
        for z in row.values():
            q = norm_int(z, m); r = math.isqrt(q)
            tot += r if r * r == q else r + 1
        worst = max(worst, tot)
    return worst

def pair_check(states, g, g2, m, L, cond, kind):
    # brute force: for each state and admissible word, enumerate all 8^L input sequences
    fails = 0
    for word in itertools.product((0, 1), repeat=L):
        if not cond(word): continue
        for v in states:
            ends = {}
            for seq in itertools.product(range(8), repeat=L):
                cur = v; A = B = 0
                for d, s in zip(word, seq):
                    x, h1, h2 = (s >> 2) & 1, (s >> 1) & 1, s & 1
                    a, b = dec(cur); na = []; nb = []
                    for k, (e1, e2) in enumerate(CORNERS):
                        s1 = a[k] + x + e1 * h1 + e2 * h2; y = s1 % 2; na.append(s1 // 2)
                        s2_ = b[k] + y + d; z = s2_ % 2; nb.append(s2_ // 2)
                        A += SIGNS[k] * y; B += SIGNS[k] * z
                    cur = enc(na, nb)
                ends.setdefault(cur, set()).add((A, B))
            ok = False
            for S in ends.values():
                if kind == "carry":
                    diffs = {a - b for a, b in S}
                    if any((t + 1) in diffs for t in diffs): ok = True; break
                else:
                    if any((a + 1, b + 1) in S for a, b in S): ok = True; break
            if not ok: fails += 1
    return fails

if __name__ == "__main__":
    out = []
    for m in (3, 4):
        for g in range(m):
            for g2 in range(m):
                if g == 0 and g2 == 0: continue
                states, pos = closure(g, g2, m)
                Ms = {d: walk_matrix(states, pos, d, g, g2, m) for d in (0, 1)}
                if g == g2:
                    for L in (3, 4):
                        w = max(block_bound(states, Ms, u, m) for u in itertools.product((0, 1), repeat=L) if u[0] != u[1])
                        out.append(f"m={m} carry g=g2={g}: |S|={len(states)} L={L} change blocks max <= {Fraction(w, 8**L)}"); print(out[-1], flush=True)
                else:
                    for L in (4, 5):
                        w = max(block_bound(states, Ms, u, m) for u in itertools.product((0, 1), repeat=L))
                        out.append(f"m={m} mixed ({g},{g2}): |S|={len(states)} L={L} all blocks max <= {Fraction(w, 8**L)}"); print(out[-1], flush=True)
    # m-free pair property (phases do not enter; use g = g2 = 0 for the state set, which is the same closure)
    states, pos = closure(1, 1, 3)
    f1 = pair_check(states, 1, 1, 3, 3, lambda u: u[0] != u[1], "carry")
    print(f"pair property, carry phase: change blocks u0!=u1, L=3: failures {f1}", flush=True)
    f2 = pair_check(states, 1, 2, 3, 4, lambda u: True, "mixed")
    print(f"pair property, mixed: all blocks, L=4: failures {f2}", flush=True)
