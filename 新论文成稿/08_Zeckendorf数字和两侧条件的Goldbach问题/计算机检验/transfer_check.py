# transfer_check.py -- transfer matrices for the two-sided sum S_N(alpha) = sum_{n + m = N} (-1)^{z(n)+z(m)} e(n alpha) (Lemma 8.5).
# Digits are read from the top. State (U, V, px, py): U F[j+1] + V F[j] is the part of N - n - m carried down;
# transition at digit j: (U, V) -> (U + V, U + N_j - x_j - y_j); legality x_j px = 0, y_j py = 0; weight (-1)^{x+y} e(x F[j] alpha).
# At the end 2U + V must be 0. F[0] = 1, F[1] = 2.
# (1) check against the direct sum; (2) for comparison, plain 2-norms of short block products on a grid (not used in the proofs).
# Run (numpy): python -I transfer_check.py > transfer_check.log
import cmath, itertools, math, time
import numpy as np
t0 = time.time()
PHI = (1 + 5 ** 0.5) / 2
F = [1, 2]
while len(F) < 80:
    F.append(F[-1] + F[-2])
# reachable carry pairs (U, V): value v = U phi + V must stay in [-1.5, 2 phi + 0.5], conjugate bounded automatically
pairs = {(0, 0)}
frontier = [(0, 0)]
while frontier:
    nxt = []
    for U, V in frontier:
        for d in (-2, -1, 0, 1):
            P = (U + V, U + d)
            v = P[0] * PHI + P[1]
            if -1.5 <= v <= 2 * PHI + 0.5 and P not in pairs:
                pairs.add(P); nxt.append(P)
    frontier = nxt
pairs = sorted(pairs)
states = [(U, V, px, py) for (U, V) in pairs for px in (0, 1) for py in (0, 1)]
idx = {s: i for i, s in enumerate(states)}
NS = len(states)
print('carry pairs: %d %s; states: %d' % (len(pairs), pairs, NS))

def mat(Nj, zph, sign=True):
    M = np.zeros((NS, NS), dtype=np.complex128)
    for (U, V, px, py), i in idx.items():
        for x in (0, 1):
            if x and px:
                continue
            for y in (0, 1):
                if y and py:
                    continue
                t = (U + V, U + Nj - x - y, x, y)
                if t in idx:
                    M[i, idx[t]] += ((-1) ** (x + y) if sign else 1) * (zph if x else 1)
    return M

def zdigits(N, K):
    d = [0] * K
    for j in range(K - 1, -1, -1):
        if F[j] <= N:
            d[j] = 1; N -= F[j]
    assert N == 0
    return d

def S_transfer(N, alpha, sign=True):
    K = 1
    while F[K] <= N:
        K += 1
    K += 2
    d = zdigits(N, K)
    v = np.zeros(NS, dtype=np.complex128)
    v[idx[(0, 0, 0, 0)]] = 1
    for j in range(K - 1, -1, -1):
        v = v @ mat(d[j], cmath.exp(2j * math.pi * F[j] * alpha), sign)
    return sum(v[i] for (U, V, px, py), i in idx.items() if 2 * U + V == 0)

# (1) check
zz = [0] * 3000
fi = 0
for n in range(1, 3000):
    while F[fi + 1] <= n:
        fi += 1
    zz[n] = 1 + zz[n - F[fi]]
for N in (100, 233, 610, 1000, 1597, 2584):
    for alpha in (0.0, 0.1234, 0.5, 1 / PHI):
        direct = sum((-1) ** (zz[n] + zz[N - n]) * cmath.exp(2j * math.pi * n * alpha) for n in range(0, N + 1))
        tr = S_transfer(N, alpha)
        cnt = S_transfer(N, 0.0, sign=False)
        assert abs(direct - tr) < 1e-6 * N, (N, alpha, direct, tr)
    assert abs(cnt - (N + 1)) < 1e-6, (N, cnt)
print('(1) transfer product = direct sum for N in {100,...,2584}, 4 frequencies; unsigned count = N+1: ok')

# (2) block test
def block(w, x, y):
    b = len(w)
    G, H = [1, 0], [0, 1]
    while len(G) < b:
        G.append(G[-1] + G[-2]); H.append(H[-1] + H[-2])
    B = np.eye(NS, dtype=np.complex128)
    for i in range(b - 1, -1, -1):           # top digit of the block first
        ph = G[i] * x + H[i] * y
        B = B @ mat(w[i], cmath.exp(2j * math.pi * ph))
    return B

def legal_words(b):
    for w in itertools.product((0, 1), repeat=b):
        if all(not (w[i] and w[i + 1]) for i in range(b - 1)):
            yield w

GRID = 24
for b in (4, 6, 8):
    worst, arg = 0.0, None
    words = list(legal_words(b))
    for w in words:
        for gx in range(GRID):
            for gy in range(GRID):
                x, y = gx / GRID, gy / GRID
                nrm = np.linalg.norm(block(w, x, y), 2) / PHI ** b
                if nrm > worst:
                    worst, arg = nrm, (w, x, y)
    print('(2) b=%d: %d legal blocks, grid %dx%d: max ||B||_2/phi^b = %.4f at w=%s, (x,y)=(%.3f,%.3f)  [%.0f s]'
          % (b, len(words), GRID, GRID, worst, ''.join(map(str, arg[0])), arg[1], arg[2], time.time() - t0), flush=True)
print('elapsed %.0f s' % (time.time() - t0))
