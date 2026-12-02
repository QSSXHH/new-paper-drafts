# X1 task 21: (a) run-product structure of G_{w,c}; (b) Fourier l^1 of G for few-change windows;
#             (c) U^2, U^3 along windows of random and structured N (exact walks); (d) exceptional density; (e) global m_N vs changes.
import numpy as np, sys, itertools
from fractions import Fraction
sys.path.insert(0, '.')
from l2n_fft import G, changes
from l2n_uk import build, Ak
def runs(w):
    out = []; s = 0
    for i in range(1, len(w) + 1):
        if i == len(w) or w[i] != w[s]: out.append((s, i - s, w[s])); s = i
    return out
def F_struct(w, c):
    """run automaton with forced break: product over runs of sigma_i(bits of x in run i)"""
    rho = len(w); Q = 1 << rho; x = np.arange(Q, dtype=np.int64); sgn = np.ones(Q, dtype=np.int64); b = c
    for (s, L, d) in runs(w):
        z = (x >> s) & ((1 << L) - 1)
        if b != d:                      # inactive run: deterministic
            if d == 0: sgn *= (-1) ** L
            b = b                       # out borrow = b = 1-d
        else:                           # active run: break at m = first 1 (d=0) / first 0 (d=1); forced out borrow 1-d
            zz = z if d == 0 else ((~z) & ((1 << L) - 1))
            m = np.where(zz == 0, L, np.log2((zz & -zz).clip(1)).astype(np.int64))
            nb = (L - m) if d == 0 else m
            sgn *= 1 - 2 * (nb & 1)
            b = 1 - d
    return sgn
def nu(w, after):
    """max number of disjoint blocks (a,1-a, +after digits), greedy"""
    i = 0; n = 0; L = 2 + after
    while i + L <= len(w):
        if w[i] != w[i + 1]: n += 1; i += L
        else: i += 1
    return n
def bits(N, lo, rho): return [(N >> (lo + i)) & 1 for i in range(rho)]
if __name__ == "__main__":
    rng = np.random.default_rng(2121)
    print("(a) run-product structure: density{G != F} vs bound sum_{active runs} 2^{-L_i}")
    tests = [[0] * 12, [0] * 9 + [1, 0, 1], [1] + [0] * 10 + [1], [0] * 4 + [1] * 4 + [0] * 4, [0, 0, 0, 1, 1, 1] * 2] + [list(rng.integers(0, 2, 12)) for _ in range(3)]
    for w in tests:
        for c in (0, 1):
            g = G(w, c); f = F_struct(w, c); dens = (g != f).mean()
            bound = sum(2.0 ** -L for (i, (s, L, d)) in enumerate(runs(w)) if i > 0 or c == d)
            print("   w=%s c=%d  runs=%d  dens(G!=F)=%.5f  bound=%.5f  %s" % ("".join(map(str, w)), c, len(runs(w)), dens, bound, "ok" if dens <= bound + 1e-12 else "FAIL"))
    print("\n(b) Fourier l^1 norm sum|G^(xi)| on Z/2^16 by number of runs (few-change windows vs random)")
    rho = 16
    for r in (1, 2, 3, 4, 6, 8):
        vals = []
        for _ in range(20):
            cuts = sorted(rng.choice(np.arange(1, rho), r - 1, replace=False)) if r > 1 else []
            w = []; d = int(rng.integers(0, 2)); prev = 0
            for ct in list(cuts) + [rho]: w += [d] * (ct - prev); prev = ct; d = 1 - d
            for c in (0, 1): vals.append(np.abs(np.fft.fft(G(w, c).astype(float)) / 2 ** rho).sum())
        print("   runs=%d: max l1 = %.2f  (mean %.2f)" % (r, max(vals), np.mean(vals)))
    vals = [np.abs(np.fft.fft(G(list(rng.integers(0, 2, rho)), c).astype(float)) / 2 ** rho).sum() for c in (0, 1) for _ in range(20)]
    print("   random windows: mean l1 = %.2f   (2^{rho/2} = %.0f)" % (np.mean(vals), 2 ** (rho / 2)))
    sys.stdout.flush()
    print("\n(c) U^2, U^3 of the window function along N (window [lam, lam+rho), max over incoming borrow c), exact walks")
    m2 = build(2); m3 = build(3)
    K = 60; lam = 12
    fam = [("random N #1", int(rng.integers(1, 2 ** 62)) * 2), ("random N #2", int(rng.integers(1, 2 ** 62)) * 2),
           ("2^60", 2 ** 60), ("5*2^50", 5 * 2 ** 50), ("5*2^20", 5 * 2 ** 20), ("(2^30+1)*2^20", (2 ** 30 + 1) * 2 ** 20),
           ("(2^30-1)*2^20", (2 ** 30 - 1) * 2 ** 20), ("(2^6+1)*2^30", (2 ** 6 + 1) * 2 ** 30),
           ("sparse 5% changes", None), ("dense: 0110 repeated", int("0110" * 15, 2) * 2)]
    for name, N in fam:
        if N is None:
            bitsN = []; d = 0
            for i in range(62):
                if rng.random() < 0.05: d = 1 - d
                bitsN.append(d)
            N = sum(b << i for i, b in enumerate(bitsN)) * 2
        row = []
        for rho in (8, 16, 24, 32, 40):
            w = bits(N, lam, rho)
            u2 = max(Ak(m2, w, c) for c in (0, 1)) ** 0.25; u3 = max(Ak(m3, w, c) for c in (0, 1)) ** 0.125
            b2 = float(Fraction(17, 32)) ** (nu(w, 1) / 4); b3 = float(Fraction(101, 256)) ** (nu(w, 2) / 8)
            row.append("rho=%d ch=%d U2=%.4f(<=%.4f) U3=%.4f(<=%.4f)" % (rho, changes(w), u2, b2, u3, b3))
        print("   %-22s" % name, " | ".join(row[i] for i in (0, 2, 4)))
        sys.stdout.flush()
    print("\n   random N: per-digit decay rate -log2(U^k)/rho at rho=40, over 200 random N (window [12,52))")
    r2 = []; r3 = []; th = []
    for _ in range(200):
        N = int(rng.integers(1, 2 ** 62)) * 2; w = bits(N, lam, 40)
        r2.append(-np.log2(max(Ak(m2, w, c) for c in (0, 1))) / 4 / 40); r3.append(-np.log2(max(Ak(m3, w, c) for c in (0, 1))) / 8 / 40)
        th.append(nu(w, 1) * np.log2(32 / 17) / 4 / 40)
    print("   U^2: min %.4f  median %.4f   (certified lower bound from nu: min %.4f median %.4f)" % (min(r2), np.median(r2), min(th), np.median(th)))
    print("   U^3: min %.4f  median %.4f" % (min(r3), np.median(r3)))
    sys.stdout.flush()
    print("\n(d) exceptional density: P(nu_2(w) < delta*rho) for uniformly random windows w of length rho (exact count by enumeration, rho=20)")
    rho = 20; cnt = {}
    allw = ((np.arange(2 ** rho)[:, None] >> np.arange(rho)) & 1)
    nus = np.array([nu(list(r), 1) for r in allw])
    for delta in (0.05, 0.1, 0.15, 0.2, 0.25):
        print("   delta=%.2f: P = %.3e" % (delta, (nus < delta * rho).mean()))
    sys.stdout.flush()
    print("\n(e) global main term |C(n)|/(n+1) (n = o-1) against changes(n), n < 2^20")
    M = 1 << 20; C = np.zeros(M + 1, dtype=np.int64); C[0] = 1
    for n in range(1, M + 1):
        C[n] = (C[n // 2] + C[n // 2 - 1] if n // 2 >= 1 else C[0] + 0) if n % 2 == 0 else -2 * C[n // 2]
    C[2] = C[1] + C[0]
    for n in range(2, M + 1, 2): C[n] = C[n // 2] + C[n // 2 - 1]
    for n in range(1, M + 1, 2): C[n] = -2 * C[n // 2]
    for n in range(2, M + 1, 2): C[n] = C[n // 2] + C[n // 2 - 1]
    ch = np.array([bin(n ^ (n >> 1)).count("1") for n in range(M + 1)])
    ratio = np.abs(C) / (np.arange(M + 1) + 1)
    for r in range(0, 21, 2):
        sel = (ch == r) & (np.arange(M + 1) % 2 == 0) & (np.arange(M + 1) >= 64)
        if sel.any(): print("   changes(n)=%2d (n even, 64<=n<2^20): max |C(n)|/(n+1) = %.4f" % (r, ratio[sel].max()))
