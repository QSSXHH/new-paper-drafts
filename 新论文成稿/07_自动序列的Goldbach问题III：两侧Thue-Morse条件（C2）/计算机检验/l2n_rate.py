# X1 task 21: (a) mixed walk vs brute force; (b) lower bounds min_{A(w)=A} ||G||_{U^2}; (c) exact rate per change on periodic words.
import itertools, numpy as np, sys
sys.path.insert(0, '.')
from l2n_fft import G, changes
from l2n_mixed import build_mixed
from l2n_uk import build
def Amix(model, w, cvec):
    n, Qs, st, den = model; v = np.ones(n)
    for d in reversed(w): v = (Qs[d] @ v) / den
    idx = int("".join(map(str, cvec)), 2)        # starts enumerated in itertools.product order
    return v[st[idx]]
m2 = build_mixed(2)
print("(a) mixed U^2 walk vs brute force (rho = 6):")
rng = np.random.default_rng(7)
for _ in range(4):
    w = list(rng.integers(0, 2, 6)); cv = tuple(int(x) for x in rng.integers(0, 2, 4))
    Q = 64; g = {c: G(w, c).astype(float) for c in (0, 1)}
    x = np.arange(Q)
    tot = 0.0
    for h1 in range(Q):
        for h2 in range(Q):
            tot += (g[cv[0]][x] * g[cv[1]][(x + h1) % Q] * g[cv[2]][(x + h2) % Q] * g[cv[3]][(x + h1 + h2) % Q]).sum()
    print("   w=%s c=%s  walk %.10f  brute %.10f" % ("".join(map(str, w)), cv, Amix(m2, w, cv), tot / Q ** 3))
sys.stdout.flush()
u2 = build(2)
def A2(w, c):
    n, Qs, st, den = u2; v = np.ones(n)
    for d in reversed(w): v = (Qs[d] @ v) / den
    return v[st[c]]
print("\n(b) rho = 16, all windows with A changes: min and max over w of max_c ||G_{w,c}||_{U^2}  (lower bounds show no decay beyond a constant per change)")
rho = 16
for A in range(0, 7):
    vals = []
    for first in (0, 1):
        for pos in itertools.combinations(range(rho - 1), A):
            w = []; d = first; ps = set(pos)
            for i in range(rho):
                w.append(d)
                if i in ps: d = 1 - d
            vals.append(max(A2(w, 0), A2(w, 1)) ** 0.25)
    print("   A=%d: #w=%5d  min %.4f  max %.4f   min^(4/(A+1)) = %.4f" % (A, len(vals), min(vals), max(vals), min(vals) ** (4 / (A + 1))))
sys.stdout.flush()
print("\n(c) periodic words (0^r 1^s)^infty: decay of ||G||_{U^2}^4 per change = spectral radius of Q_0^r Q_1^s ^(1/2)")
n, Qs, st, den = u2
Qd = {d: Qs[d].toarray() / den for d in (0, 1)}
best = (0, None)
for r in range(1, 9):
    row = []
    for s in range(1, 9):
        M = np.linalg.matrix_power(Qd[0], r) @ np.linalg.matrix_power(Qd[1], s)
        sr = max(abs(np.linalg.eigvals(M))) ** 0.5
        row.append(sr)
        if sr > best[0]: best = (sr, (r, s))
    print("   r=%d: %s" % (r, " ".join("%.3f" % x for x in row)))
print("   worst (slowest) per-change factor %.4f at (r,s)=%s; certified per change (17/32)^(1/3) = %.4f" % (best[0], best[1], (17 / 32) ** (1 / 3)))
