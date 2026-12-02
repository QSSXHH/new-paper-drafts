# twosided_b18.py -- bounds for the two-sided sum at alpha in {0, 1/2} with integer block matrices of length b = 18 (Section 8.5).
# B_w is an integer matrix, stored exactly in float64. G = B^T B is exact (all partial sums < 2^53, asserted). Then
#   ||B_w||_2^2 = lambda_max(G) <= ||G^8||_inf^(1/8)          (spectral radius <= any induced norm)
# and G^8 is computed by three squarings with a running entrywise error bound E (|fl(AB) - AB| <= gamma_n |A||B|,
# gamma_n = n u/(1 - n u), u = 2^-53): A' = fl(A A), E' = |A| E + E |A| + E E + gamma_n (|A||A|) (1 + 4u).
# Output: rigorous upper bound for gamma_b = max_w ||B_w||_2^(1/b) / phi.
# Run (numpy): python -I twosided_b18.py > twosided_b18.log
import itertools, math, time
import numpy as np
t0 = time.time()
PHI = (1 + 5 ** 0.5) / 2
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
def digit(Nj, z):
    M = np.zeros((NS, NS))
    for (U, V, px, py), i in idx.items():
        for x in (0, 1):
            if x and px: continue
            for y in (0, 1):
                if y and py: continue
                t = (U + V, U + Nj - x - y, x, y)
                if t in idx:
                    M[i, idx[t]] += ((-1) ** (x + y)) * (z if x else 1)
    return M
u = 2.0 ** -53
gam_n = NS * u / (1 - NS * u)
b = 18
W = [w for w in itertools.product((0, 1), repeat=b) if not any(w[i] and w[i + 1] for i in range(b - 1))]
cache = {(Nj, z): digit(Nj, z) for Nj in (0, 1) for z in (1, -1)}
for alpha in (0.0, 0.5):
    worst, arg = 0.0, None
    for s in ([0] if alpha == 0 else [0, 1, 2]):
        zs = [1 if alpha == 0 else (-1) ** F[s + i] for i in range(b)]
        relerr = 0.0
        for c0 in range(0, len(W), 1500):                     # chunks keep the memory below 1 GB
            Wc = W[c0:c0 + 1500]
            Bs = np.empty((len(Wc), NS, NS))
            for k, w in enumerate(Wc):
                B = np.eye(NS)
                for i in range(b - 1, -1, -1):
                    B = B @ cache[(w[i], zs[i])]
                Bs[k] = B
            assert np.abs(Bs).max() ** 2 * NS < 2 ** 53          # G = B^T B exact
            A = np.transpose(Bs, (0, 2, 1)) @ Bs
            del Bs
            E = np.zeros_like(A)
            for _ in range(3):
                aA = np.abs(A)
                A2 = A @ A
                E = (aA @ E + E @ aA + E @ E + gam_n * (aA @ aA)) * (1 + 4 * u)
                A = A2
            del aA, A2
            rows = (np.abs(A) + E).sum(axis=2).max(axis=1) * (1 + 1e-12)   # ||G^8||_inf upper bound, per word
            relerr = max(relerr, float((E.sum(axis=2).max(axis=1) / np.abs(A).sum(axis=2).max(axis=1)).max()))   # error / bound, largest row
            gw = (rows ** (1 / 16)) ** (1 / b) / PHI                      # rows^(1/16) >= ||B_w||_2
            k = int(gw.argmax())
            if gw[k] > worst:
                worst, arg = float(gw[k]), (s, ''.join(map(str, Wc[k])))
        print('  alpha=%.1f alignment %d: %d words, running max of the rigorous gamma bound %.5f, max of (largest error row sum)/(largest row sum of |A|) %.2e  [%.0f s]'
              % (alpha, s, len(W), worst, relerr, time.time() - t0), flush=True)
    print('b=%d (theta,theta\')=(1/2,1/2) alpha=%.1f: rigorous gamma_b <= %.5f (alignment %d, word %s); c = -log(gamma)/log(phi) >= %.4f'
          % (b, alpha, worst, arg[0], arg[1], -math.log(worst) / math.log(PHI)), flush=True)
print('elapsed %.0f s' % (time.time() - t0))
