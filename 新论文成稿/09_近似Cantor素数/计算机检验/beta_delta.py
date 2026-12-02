# X1 task 9 (c): beta-threshold as a function of the L-infinity saving delta (min(Linf, L2) scheme, tail only).
import numpy as np
l = np.log(1.5) / np.log(3)
S = np.linspace(0.5, 0.995, 4001)
def gH(s): return np.minimum(2.4 * (1 - s), np.where(s >= 0.75, 3 * (1 - s) / (3 * s - 1), 9))
def gC(s): return 2.4 * (1 - s)
def ok(beta, g, d):
    U = np.linspace(0, beta, 201)[:, None]
    E = np.minimum(S - 1 + U * g(S) - d * U, S - 1 + U * l / 2 + U * g(S) / 2)
    return E.max() < 0
def th(g, d):
    lo, hi = 0.0, 1.0
    for _ in range(40):
        m = (lo + hi) / 2
        lo, hi = (m, hi) if ok(m, g, d) else (lo, m)
    return lo
for d in [0.0, 0.0654649, 0.08, 0.10, 0.12, 0.158, 0.19]:
    print("delta=%.4f  12/5: beta<%.4f   Huxley profile: beta<%.4f" % (d, th(gC, d), th(gH, d)))
