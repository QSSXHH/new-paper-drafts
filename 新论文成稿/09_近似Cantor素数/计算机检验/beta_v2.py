# X1 task 9: independent check of the beta-thresholds (L-infinity, L2, and their pointwise minimum) for P1u.
# Exponents in units of log x, level u = i log3/log x in [0, beta], head exponent alpha (T = x^{alpha+o(1)}):
#   Linf : E_inf = s-1 + (u+alpha) g(s) - d0 u
#   L2   : E_2   = s-1 + (u*l + alpha)/2 + (u+alpha) g(s)/2,  l = log_3(3/2)  (per-level Parseval, factor ((3/2)^i T)^{1/2})
# g(s) = (1-s) A(s) is the density exponent.  We need max_{s in [1/2, 0.995], u in [0,beta]} min(...) < 0.
import numpy as np
d0 = 0.5 * np.log(2 / np.sqrt(3)) / np.log(3)
l = np.log(1.5) / np.log(3)
def g_const(s): return 2.4 * (1 - s)
def g_MH(s):   return np.where(s <= 0.75, 3 * (1 - s) / (2 - s), 3 * (1 - s) / (3 * s - 1))
def g_H(s):    return np.minimum(2.4 * (1 - s), np.where(s >= 0.75, 3 * (1 - s) / (3 * s - 1), 9))   # 12/5 below 3/4, Huxley above
S = np.linspace(0.5, 0.995, 4001)
def worst(beta, g, alpha=0.0, use_l2=True, use_linf=True):
    U = np.linspace(0, beta, 401)[:, None]
    Einf = S - 1 + (U + alpha) * g(S) - d0 * U
    E2 = S - 1 + (U * l + alpha) / 2 + (U + alpha) * g(S) / 2
    if use_l2 and use_linf: E = np.minimum(Einf, E2)
    elif use_l2: E = E2
    else: E = Einf
    i = np.unravel_index(np.argmax(E), E.shape)
    return E.max(), S[i[1]], U[i[0], 0]
def thresh(g, alpha=0.0, **kw):
    lo, hi = 0.0, 1.0
    for _ in range(50):
        mid = (lo + hi) / 2
        if worst(mid, g, alpha, **kw)[0] < 0: lo = mid
        else: hi = mid
    return lo, worst(lo * 0.999999, g, alpha, **kw)
print("d0 = %.7f, l = %.7f, l/2 + d0 = %.7f (should be 1/4)" % (d0, l, l / 2 + d0))
print("closed forms: 5/(12-10d0)=%.6f  5/(12-20d0)=%.6f  5/(12-24d0)=%.6f  4/(9-18d0)=%.6f"
      % (5 / (12 - 10 * d0), 5 / (12 - 20 * d0), 5 / (12 - 24 * d0), 4 / (9 - 18 * d0)))
for name, g in [("12/5 const", g_const), ("Montgomery<=3/4, Huxley>=3/4", g_MH), ("12/5 <=3/4, Huxley>=3/4 (no Montgomery)", g_H)]:
    for lab, kw in [("Linf only", dict(use_l2=False)), ("L2 only", dict(use_linf=False)), ("min(Linf,L2)", {})]:
        b, (val, s, u) = thresh(g, **kw)
        print("%-40s %-13s beta* = %.5f   (bottleneck sigma = %.4f, u/beta = %.3f)" % (name, lab, b, s, u / max(b, 1e-9)))
print("margin of E_2 at sigma=3/4, u=beta=0.5114 (MH):", 0.75 - 1 + (0.5114 * l) / 2 + 0.5114 * 0.6 / 2)
print("\nTheorem 2 (head alpha + tail beta), 12/5 const: old condition 6/5(a+b)-d0 b<1/2 vs min(Linf,L2):")
for a in [0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3]:
    old = (0.5 - 1.2 * a) / (1.2 - d0)
    new = thresh(g_const, alpha=a)[0]
    newH = thresh(g_H, alpha=a)[0]
    print("alpha=%.2f  old beta<%.4f   L2+Linf (12/5) beta<%.4f   L2+Linf (Huxley) beta<%.4f" % (a, max(old, 0), new, newH))
