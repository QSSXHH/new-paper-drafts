# uf2_assembly.py -- the constants of the proof of Theorem 8.8.
# (1) The trimmed transfer product (25 states) equals the direct sum S_N(alpha) = sum_{n<=N} (-1)^{z(n)+z(N-n)} e(n alpha).
# (2) |S_N(alpha)| <= ||e R||_2 ||R^{-1} a||_2 * Ctop * Lam^{floor(K/b)}, Lam = (gamma phi)^b the certified block bound,
#     Ctop = max over Zeckendorf words of length < b of prod m_{w_j} (m_d = ||R^{-1}Q0R|| + ||R^{-1}Q1R||), K = number of digits.
# (3) Numerical sanity: the bound against max_alpha |S_N(alpha)| (FFT) for some N.
# Run (numpy): python -I uf2_assembly.py 4 0.974833 uf2_R.txt > uf2_assembly.log
import cmath, itertools, math, sys
import numpy as np
PHI = (1 + 5 ** 0.5) / 2
b = int(sys.argv[1]); gam = float(sys.argv[2]); Rfile = sys.argv[3]
F = [1, 2]
while len(F) < 60:
    F.append(F[-1] + F[-2])
pairs = {(0, 0)}; frontier = [(0, 0)]
while frontier:
    nxt = []
    for U, V in frontier:
        for d in (-2, -1, 0, 1):
            P = (U + V, U + d); v = P[0] * PHI + P[1]
            if -1.5 <= v <= 2 * PHI + 0.5 and P not in pairs:
                pairs.add(P); nxt.append(P)
    frontier = nxt
states = [(U, V, px, py) for (U, V) in sorted(pairs) for px in (0, 1) for py in (0, 1)]
idx = {s: i for i, s in enumerate(states)}; NS = len(states)
def parts(Nj):
    M0 = np.zeros((NS, NS)); M1 = np.zeros((NS, NS))
    for (U, V, px, py), i in idx.items():
        for x in (0, 1):
            if x and px: continue
            for y in (0, 1):
                if y and py: continue
                t = (U + V, U + Nj - x - y, x, y)
                if t in idx:
                    (M1 if x else M0)[i, idx[t]] += (-1) ** (x + y)
    return M0, M1
PP = {0: parts(0), 1: parts(1)}
adj = sum(np.abs(PP[d][0]) + np.abs(PP[d][1]) for d in (0, 1)) > 0
R0 = {idx[(0, 0, 0, 0)]}; fr = list(R0)
while fr:
    i = fr.pop()
    for j in np.nonzero(adj[i])[0]:
        if j not in R0: R0.add(int(j)); fr.append(int(j))
C = {i for s, i in idx.items() if 2 * s[0] + s[1] == 0}; fr = list(C)
while fr:
    j = fr.pop()
    for i in np.nonzero(adj[:, j])[0]:
        if i not in C: C.add(int(i)); fr.append(int(i))
K_ = sorted(R0 & C); Kx = np.array(K_); n = len(K_)
Q = {d: (PP[d][0][np.ix_(Kx, Kx)], PP[d][1][np.ix_(Kx, Kx)]) for d in (0, 1)}
e = np.zeros(n); e[K_.index(idx[(0, 0, 0, 0)])] = 1
a = np.array([1.0 if 2 * states[i][0] + states[i][1] == 0 else 0.0 for i in K_])
print('trimmed states: %d; accepting states among them: %d' % (n, int(a.sum())))
def zdig(N, K):
    d = [0] * K
    for j in range(K - 1, -1, -1):
        if F[j] <= N: d[j] = 1; N -= F[j]
    return d
def S_trim(N, alpha):
    K = 1
    while F[K] <= N: K += 1
    d = zdig(N, K)
    v = e.astype(complex)
    for j in range(K - 1, -1, -1):
        v = v @ (Q[d[j]][0] + cmath.exp(2j * math.pi * F[j] * alpha) * Q[d[j]][1])
    return v @ a, K
NM = 30000
z = [0] * (NM + 1); fi = 0
for m_ in range(1, NM + 1):
    while F[fi + 1] <= m_: fi += 1
    z[m_] = 1 + z[m_ - F[fi]]
for N in (1, 2, 7, 100, 233, 987, 1000, 4181, 10000, 28656):
    for alpha in (0.0, 0.5, 0.1234, 1 / PHI, 0.31):
        d = sum((-1) ** (z[k] + z[N - k]) * cmath.exp(2j * math.pi * k * alpha) for k in range(N + 1))
        s, K = S_trim(N, alpha)
        assert abs(d - s) < 1e-8 * (N + 1), (N, alpha, d, s)
print('(1) trimmed transfer product = direct sum for 10 values of N up to 28656 and 5 frequencies: ok')
R = np.loadtxt(Rfile); Ri = np.linalg.inv(R)
m = {dd: np.linalg.norm(Ri @ Q[dd][0] @ R, 2) + np.linalg.norm(Ri @ Q[dd][1] @ R, 2) for dd in (0, 1)}
Ctop = 1.0
for r in range(1, b):
    for w in itertools.product((0, 1), repeat=r):
        if any(w[i] and w[i + 1] for i in range(r - 1)): continue
        Ctop = max(Ctop, float(np.prod([m[x] for x in w])))
ce = np.linalg.norm(e @ R); ca = np.linalg.norm(Ri @ a)
Lam = (gam * PHI) ** b
print('(2) ||e R|| = %.4f, ||R^{-1} a|| = %.4f, Ctop = %.2f, Lam = (%.6f phi)^%d = %.5f' % (ce, ca, Ctop, gam, b, Lam))
C0 = ce * ca * Ctop
c = -math.log(gam) / math.log(PHI)
print('    |S_N(alpha)| <= %.1f * Lam^floor(K/%d) <= %.1f * N^(1 - %.5f)   (Lam^floor(K/b) <= (gamma phi)^K; phi^(K-1) <= F_{K-1} <= N; K > log_phi N - 1)' % (C0, b, C0 * PHI / gam, c))
for N in (F[18] - 1, F[19], F[20] + F[17] + 5, 25000):
    w = np.array([(-1) ** (z[k] + z[N - k]) for k in range(N + 1)], dtype=float)
    P = 1 << (N.bit_length() + 3)
    S = np.abs(np.fft.fft(w, P)).max()
    K = 1
    while F[K] <= N: K += 1
    print('(3) N = %6d (K = %d): max_alpha |S_N| ~ %.1f;  bound C0 Lam^floor(K/b) = %.1f' % (N, K, S, C0 * Lam ** (K // b)))
