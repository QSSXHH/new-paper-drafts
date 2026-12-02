"""Task 16 (V7): structure of the Zeckendorf reflection y -> F - 1 - y and of z(N - n).
[A] D(y) = z(y) + z(F_K - 1 - y): range, and whether it is a block-additive function of y (exact linear fit on pattern counts).
[B] Locality: is the suffix (last w' digits) of F_K - 1 - y determined by the suffix (last w'' digits) of y?  And prefixes?
[C] Same for N - n with general N (not F_K - 1).
Zeckendorf digits: n = sum_{i>=2} eps_i F_i, F_2 = 1, F_3 = 2, F_4 = 3, ... (no two consecutive ones).
Run: /e/Anaconda/python -I zeck_structure.py > zeck_structure.log
"""
import itertools
import numpy as np

FIB = [1, 2]
while FIB[-1] < 1 << 26:
    FIB.append(FIB[-1] + FIB[-2])


def zdigits(n, L):
    """Zeckendorf digits of n, least significant first, length L (positions F_2=1, F_3=2, ...)."""
    out = [0] * L
    for i in range(L - 1, -1, -1):
        if FIB[i] <= n:
            out[i] = 1
            n -= FIB[i]
    assert n == 0
    return out


def z_table(M):
    z = np.zeros(M, dtype=np.int64)
    k = 0
    while k + 1 < len(FIB) and FIB[k] < M:
        lo, hi = FIB[k], min(FIB[k + 1], M)
        z[lo:hi] = 1 + z[0:hi - lo]
        k += 1
    return z


# [A] ---------------------------------------------------------------
print("[A] D(y) = z(y) + z(F-1-y) on 0 <= y < F")
for K in (10, 14, 18):
    F = FIB[K]           # F_{K+2} in the F_2 = 1 convention
    z = z_table(F)
    y = np.arange(F)
    D = z[y] + z[F - 1 - y]
    vals, cnts = np.unique(D, return_counts=True)
    print(f"  F = {F} (L = {K} digits): D ranges over {vals.min()}..{vals.max()}; distribution {dict(zip(vals.tolist(), cnts.tolist()))}")
    # block-additive test: regress D on counts of all patterns of length <= 4 in the padded word
    L = K
    feats = []
    pats = [p for r in (1, 2, 3, 4) for p in itertools.product((0, 1), repeat=r)]
    sample = np.random.default_rng(1).choice(F, size=min(F, 4000), replace=False)
    X, Yv = [], []
    for v in sample:
        w = [0] + zdigits(int(v), L) + [0]
        row = [1.0]
        for p in pats:
            r = len(p)
            row.append(sum(1 for i in range(len(w) - r + 1) if tuple(w[i:i + r]) == p))
        X.append(row); Yv.append(int(D[v]))
    X = np.array(X); Yv = np.array(Yv, dtype=float)
    coef, res, rank, _ = np.linalg.lstsq(X, Yv, rcond=None)
    err = np.abs(X @ coef - Yv).max()
    print(f"     best fit of D by counts of patterns of length <= 4 (incl. boundary zeros): max error {err:.3f}")

# [B] ---------------------------------------------------------------
print("[B] locality of y -> F-1-y (F = F_{L+2}, L = 20 digits)")
L = 24
F = FIB[L]
rng = np.random.default_rng(2)
ys = rng.choice(F, size=20000, replace=False)
W = [zdigits(int(v), L) for v in ys]
Wc = [zdigits(int(F - 1 - v), L) for v in ys]
W_B, Wc_B = W, Wc
for wout in (1, 2, 4, 6):
    for win in (wout, wout + 2, wout + 4, wout + 8, wout + 12, L):
        table = {}
        bad = 0
        for a, b in zip(W, Wc):
            key = tuple(a[:win]); val = tuple(b[:wout])
            if key in table and table[key] != val:
                bad += 1
            table.setdefault(key, val)
        if bad == 0:
            print(f"   suffix: last {wout} digits of F-1-y are determined by last {win} digits of y")
            break
    else:
        print(f"   suffix: last {wout} digits of F-1-y NOT determined by any shorter suffix of y (tested up to {L})")
for wout in (1, 2, 4, 6):
    for win in (wout, wout + 2, wout + 4, wout + 8, wout + 12, L):
        table = {}
        bad = 0
        for a, b in zip(W, Wc):
            key = tuple(a[L - win:]); val = tuple(b[L - wout:])
            if key in table and table[key] != val:
                bad += 1
            table.setdefault(key, val)
        if bad == 0:
            print(f"   prefix: first {wout} digits of F-1-y are determined by first {win} digits of y")
            break
    else:
        print(f"   prefix: first {wout} digits NOT determined by any shorter prefix (tested up to {L})")

# [C] ---------------------------------------------------------------
L = 24
print("[C] locality of n -> N - n for random N (L = 24)")
for trial in range(3):
    N = int(rng.integers(FIB[L - 1], FIB[L]))
    ns = rng.choice(N, size=20000, replace=False)
    W = [zdigits(int(v), L) for v in ns]
    Wc = [zdigits(int(N - v), L) for v in ns]
    res = []
    for wout in (1, 2, 4):
        found = None
        for win in range(wout, L + 1):
            table = {}; bad = 0
            for a, b in zip(W, Wc):
                key = tuple(a[:win]); val = tuple(b[:wout])
                if key in table and table[key] != val:
                    bad += 1; break
                table.setdefault(key, val)
            if bad == 0:
                found = win; break
        res.append((wout, found))
    print(f"   N = {N}: (suffix length out, suffix length in needed) = {res}")

# [D] carries: how far does a borrow travel?  max over y of the length of the window that changes when y -> y+1 (odometer)
z = None
print("[D] odometer y -> y+1 rewrites up to L digits: e.g. 101010...1 + 1 = 1000...0; max change window over y < F_22:",
      max(sum(1 for a, b in zip(zdigits(v, 22), zdigits(v + 1, 22)) if a != b) for v in range(FIB[20] - 1)))

# [E] sliding-window test: is output digit i of F-1-y a function of input digits i-a..i+b?
print("[E] sliding-block test for y -> F-1-y, L = 24, output position i = 12")
i0 = 12
found = None
for tot in range(0, 13):
    for a in range(0, tot + 1):
        b = tot - a
        table = {}; ok = True
        for u, v in zip(W_B, Wc_B):
            key = tuple(u[max(0, i0 - a): i0 + b + 1]); val = v[i0]
            if table.setdefault(key, val) != val:
                ok = False; break
        if ok:
            found = (a, b); break
    if found:
        break
print("   minimal window (below, above) =", found)
