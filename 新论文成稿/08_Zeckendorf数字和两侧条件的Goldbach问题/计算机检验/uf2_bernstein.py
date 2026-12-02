# uf2_bernstein.py -- certificate of Proposition 8.7: for every Zeckendorf word w of length b and every (x, y) in R^2,
#   ||R^{-1} B_w(x, y) R||_2 <= M_cert,  B_w(x, y) = M(w_{b-1}, z_{b-1}) ... M(w_0, z_0),  M(d, z) = Q0[d] + z Q1[d],
#   z_i = e(G_i x + H_i y)   (trimmed automaton, 25 states).
# Method. X_w(x, y) = R^{-1} B_w R is a matrix trigonometric polynomial whose x-frequencies lie in [0, Dx], Dx = sum_i G_i, and
# y-frequencies in [0, Dy], Dy = sum_i H_i. Let M = sup_{R^2} max_w ||X_w||. For unit vectors u, v the function
# g = e(-(Dx x + Dy y)/2) u^* X_w v has exponential type pi Dx in x and pi Dy in y and |g| <= M, so by Bernstein's inequality
# |d g/dx| <= pi Dx M and |d g/dy| <= pi Dy M. Every point is within h/2 (in each coordinate) of a point of the grid of cell
# centres, h = 1/G, hence M <= max_grid + (h/2) pi (Dx + Dy) M, i.e. M <= max_grid / (1 - pi h (Dx + Dy)/2).
# Floating point: ||X||^2 = lambda_max(X^* X) by eigvalsh; R^{-1} computed with E = Ri R - I, true norm <= computed/(1-||E||);
# a relative slack 1e-9 covers rounding (relative errors here are ~1e-13).
# Run (numpy): python -I uf2_bernstein.py 4 1024 uf2_R.txt [nproc] > uf2_bernstein.log
import hashlib, itertools, math, sys, time
import numpy as np
from multiprocessing import Pool
PHI = (1 + 5 ** 0.5) / 2

def build():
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
    K = np.array(sorted(R0 & C))
    return {d: (PP[d][0][np.ix_(K, K)], PP[d][1][np.ix_(K, K)]) for d in (0, 1)}, [states[i] for i in K]

def setup(b, Rfile):
    Q, kept = build()
    R = np.loadtxt(Rfile); Ri = np.linalg.inv(R)
    n = R.shape[0]
    T0 = {d: Ri @ Q[d][0] @ R for d in (0, 1)}; T1 = {d: Ri @ Q[d][1] @ R for d in (0, 1)}
    G, H = [1, 0], [0, 1]
    while len(G) < b:
        G.append(G[-1] + G[-2]); H.append(H[-1] + H[-2])
    W = [w for w in itertools.product((0, 1), repeat=b) if not any(w[i] and w[i + 1] for i in range(b - 1))]
    return T0, T1, G[:b], H[:b], W, n, R, Ri, kept

ARGS = None
def work(job):
    b, Rfile, GN, rows = job
    T0, T1, G, H, W, n, R, Ri, kept = setup(b, Rfile)
    h = 1.0 / GN
    best = (0.0, None)
    ys = (np.arange(GN) + 0.5) * h
    for r in rows:
        X = np.full(GN, (r + 0.5) * h); Y = ys
        Z = [np.exp(2j * np.pi * (G[i] * X + H[i] * Y)) for i in range(b)]
        for w in W:
            B = np.broadcast_to(np.eye(n, dtype=complex), (GN, n, n)).copy()
            for i in range(b - 1, -1, -1):
                B = B @ T0[w[i]] + Z[i][:, None, None] * (B @ T1[w[i]])
            lam = np.linalg.eigvalsh(np.conj(np.transpose(B, (0, 2, 1))) @ B)[:, -1]
            k = int(lam.argmax())
            if lam[k] > best[0]:
                best = (float(lam[k]), (float(X[k]), float(Y[k]), ''.join(map(str, w))))
    return best

if __name__ == '__main__':
    t0 = time.time()
    b = int(sys.argv[1]); GN = int(sys.argv[2]); Rfile = sys.argv[3]; NPROC = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    T0, T1, G, H, W, n, R, Ri, kept = setup(b, Rfile)
    Eerr = np.linalg.norm(Ri @ R - np.eye(n), 2); assert Eerr < 1e-8
    Dx, Dy = sum(G), sum(H)
    print('b=%d, words %d, n=%d, R file %s (md5 %s), cond(R) = %.2f, ||Ri R - I|| = %.1e; Dx = %d, Dy = %d; grid %d^2 (cell centres)'
          % (b, len(W), n, Rfile, hashlib.md5(open(Rfile, 'rb').read()).hexdigest(), np.linalg.cond(R), Eerr, Dx, Dy, GN), flush=True)
    jobs = [(b, Rfile, GN, list(range(r0, min(GN, r0 + 16)))) for r0 in range(0, GN, 16)]
    best = (0.0, None)
    with Pool(NPROC) as pool:
        for k, res in enumerate(pool.imap_unordered(work, jobs)):
            if res[0] > best[0]: best = res
            if (k + 1) % max(1, len(jobs) // 8) == 0:
                print('  %d/%d row blocks done, running max ||X||^(1/b)/phi = %.6f  [%.0f s]' % (k + 1, len(jobs), math.sqrt(best[0]) ** (1 / b) / PHI, time.time() - t0), flush=True)
    mg = math.sqrt(best[0]) * (1 + 1e-9) / (1 - Eerr)
    fac = 1 - math.pi * (1.0 / GN) * (Dx + Dy) / 2
    assert fac > 0
    Mc = mg / fac
    gam = Mc ** (1 / b) / PHI
    print('max over grid of ||R^{-1} B_w R||_2 = %.6f at (x, y, w) = %s' % (mg, best[1]))
    print('Bernstein factor 1/(1 - pi h (Dx+Dy)/2) = %.6f' % (1 / fac))
    print('CERTIFIED: sup over T^2 and all legal words of length %d of ||B_w||_* <= %.6f = (%.6f phi)^%d; exponent c = -log(gamma)/log(phi) = %.5f  [%.0f s]'
          % (b, Mc, gam, b, -math.log(gam) / math.log(PHI), time.time() - t0))
