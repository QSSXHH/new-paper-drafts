# zeck_B2_adversarial.py -- V7 task 56: adversarial numerics for Lemma B2 (integers only; phi is used only for reference measures).
# Usage: python -I zeck_B2_adversarial.py > zeck_B2_adversarial.log
#  A1  locked low-digit direction: fraction of family pairs (d,y) with ||d^2 y phi|| small, detected exactly as
#      "the lowest lambda-2 Zeckendorf digits of d^2|y| vanish" (DMS Lemma 4.1: v(m,lambda) = 0 <=> {m phi} in A_lambda(0),
#      an arc around 0 of length gamma^{2-lambda}).  Compared with the expected density gamma^{2-lambda}.
#  A2  the same pairs are genuinely bad: joint law of the low digits of (n alpha, n gamma), n < N, far from the product law.
#  A3  locked window direction: over many random family members, the tail of |joint/product - 1| for K(alpha) ∩ K(gamma),
#      and the fraction of members with deviation > 0.25, as A, D vary.  Plus pairs chosen with d^2|y| having a zero
#      digit block on the window (the window-locked candidates).
import numpy as np

FIB = [1, 2]
while FIB[-1] < 2 ** 62:
    FIB.append(FIB[-1] + FIB[-2])
FIB = FIB[:-1]
GAM = (1 + 5 ** 0.5) / 2


def low_part(X, l):
    X = np.asarray(X, dtype=np.int64).copy()
    low = np.zeros(X.shape, dtype=np.int64)
    for idx in range(len(FIB) - 1, -1, -1):
        F = np.int64(FIB[idx]); m = X >= F
        if idx + 2 < l:
            low += F * m
        X -= F * m
    return low


def window_zero(X, a, w):
    X = np.asarray(X, dtype=np.int64).copy()
    ok = np.ones(X.shape, dtype=bool)
    for idx in range(len(FIB) - 1, -1, -1):
        F = np.int64(FIB[idx]); m = X >= F
        if a <= idx + 2 < a + w:
            ok &= ~m
        X -= F * m
    return ok


def family_pairs(A, D):
    ds, ys = [], []
    for d in range(D + 1, 2 * D + 1):
        Y = A // d
        for y in range(1, Y + 1):
            ds.append(d); ys.append(y)
    return np.array(ds, dtype=np.int64), np.array(ys, dtype=np.int64)


def A1(settings, lams):
    print("A1  fraction of family pairs (d, y), d in (D,2D], 1 <= y <= A/d, with v(d^2 y, lambda) = 0  [expected gamma^{2-lambda}]")
    for (A, D) in settings:
        d, y = family_pairs(A, D)
        m = d * d * y
        line = []
        for lam in lams:
            frac = (low_part(m, lam) == 0).mean()
            line.append(f"lam={lam}: {frac:.5f} (exp {GAM**(2-lam):.5f}, ratio {frac/GAM**(2-lam):.2f})")
        print(f"    A = 2^{int(np.log2(A))}, D = 2^{int(np.log2(D))}, #pairs = {len(m)}:  " + ";  ".join(line))


def joint_low_dev(alpha, gamma, N, l):
    n = np.arange(N, dtype=np.int64)
    la, lg = low_part(n * alpha, l), low_part(n * gamma, l)
    Fl, Fl1 = FIB[l - 2], FIB[l - 3]
    meas = np.array([GAM ** (2 - l) if u < Fl1 else GAM ** (1 - l) for u in range(Fl)]); meas /= meas.sum()
    cnt = np.zeros((Fl, Fl)); np.add.at(cnt, (la, lg), 1); cnt /= N
    return np.abs(cnt - np.outer(meas, meas)).max()


def A2(A, D, N, lam, l, rng, nshow=8):
    d, y = family_pairs(A, D)
    m = d * d * y
    bad = np.nonzero(low_part(m, lam) == 0)[0]
    good = rng.choice(len(m), size=nshow, replace=False)
    print(f"A2  A = 2^{int(np.log2(A))}, D = 2^{int(np.log2(D))}, N = {N}: joint low-digit law [2,{l}) of (n alpha, n gamma),"
          f" for pairs with v(d^2 y, {lam}) = 0 (locked) against random pairs")
    def dev_for(i):
        dd, yy = int(d[i]), int(y[i])
        for a1 in range(A + 1, 2 * A):
            if np.gcd(a1, dd) == 1 and a1 + dd * yy <= 2 * A:
                return joint_low_dev(a1 * dd, (a1 + dd * yy) * dd, N, l)
        return np.nan
    db = [dev_for(i) for i in bad[:nshow]]
    dg = [dev_for(i) for i in good]
    print(f"    locked pairs ({len(bad)} of {len(m)}): max|joint - product| = " + ", ".join(f"{v:.4f}" for v in db))
    print(f"    random pairs: max|joint - product| = " + ", ".join(f"{v:.4f}" for v in dg))


def A3(settings, Bs, a, w, nfam, rng, thr=0.25):
    k = np.arange(Bs, dtype=np.int64)
    print(f"A3  window [{a},{a+w}) (F_a = {FIB[a-2]}), B_s = {Bs}: tail of |joint/product - 1| over {nfam} random family members")
    for (A, D) in settings:
        devs = []
        for _ in range(nfam):
            while True:
                dd = int(rng.integers(D + 1, 2 * D + 1)); a1 = int(rng.integers(A + 1, 2 * A + 1))
                if np.gcd(a1, dd) == 1:
                    break
            yy = int(rng.integers(1, max(2, A // dd + 1)))
            if a1 + dd * yy > 2 * A:
                yy = -yy
            za = window_zero(k * (a1 * dd), a, w); zg = window_zero(k * ((a1 + dd * yy) * dd), a, w)
            pa, pg, pj = za.mean(), zg.mean(), (za & zg).mean()
            devs.append(abs(pj / (pa * pg) - 1))
        devs = np.array(devs)
        print(f"    A = 2^{int(np.log2(A))}, D = 2^{int(np.log2(D))}, D^2 = {D*D} vs F_a: deviation quantiles 50/90/99/max ="
              f" {np.quantile(devs,0.5):.3f}/{np.quantile(devs,0.9):.3f}/{np.quantile(devs,0.99):.3f}/{devs.max():.3f};"
              f" fraction > {thr}: {(devs>thr).mean():.4f}")


def A3_locked(A, D, Bs, a, w, rng, nshow=6):
    """window-locked candidates: d^2 |y| with zero digits on [a - 4, a + w + 4) and small enough that k d^2 y stays below a for small k"""
    d, y = family_pairs(A, D)
    m = d * d * y
    cand = np.nonzero(window_zero(m, max(2, a - 4), w + 8))[0]
    k = np.arange(Bs, dtype=np.int64)
    out = []
    for i in cand[:nshow]:
        dd, yy = int(d[i]), int(y[i])
        for a1 in range(A + 1, 2 * A):
            if np.gcd(a1, dd) == 1 and a1 + dd * yy <= 2 * A:
                break
        za = window_zero(k * (a1 * dd), a, w); zg = window_zero(k * ((a1 + dd * yy) * dd), a, w)
        pa, pg, pj = za.mean(), zg.mean(), (za & zg).mean()
        out.append(pj / (pa * pg))
    print(f"A3' window-locked candidates (d^2 y with a zero block around the window), A = 2^{int(np.log2(A))}, D = 2^{int(np.log2(D))}:"
          f" {len(cand)} of {len(m)} pairs; joint/product for the first ones: " + ", ".join(f"{v:.2f}" for v in out))


if __name__ == "__main__":
    rng = np.random.default_rng(20261130)
    A1([(2 ** 14, 2 ** 5), (2 ** 14, 2 ** 7), (2 ** 14, 2 ** 9), (2 ** 16, 2 ** 7), (2 ** 16, 2 ** 10), (2 ** 18, 2 ** 9)], lams=[8, 12, 16])
    A2(A=2 ** 14, D=2 ** 7, N=2 ** 15, lam=16, l=6, rng=rng)
    A3([(2 ** 10, 2 ** 5), (2 ** 12, 2 ** 7), (2 ** 14, 2 ** 9)], Bs=2 ** 13, a=14, w=3, nfam=1500, rng=rng)
    A3_locked(A=2 ** 12, D=2 ** 7, Bs=2 ** 13, a=14, w=3, rng=rng)


def A4(A, D, Bs, a, w, lam, rng, nshow=6, e=None):
    """window-locked pairs proper: ||d^2 y phi^{-a}|| = ||d^2 y F_a phi|| and ||d^2 y phi^{-a-1}|| = ||d^2 y F_{a+1} phi|| both small,
    detected exactly as v(d^2 y F_a, lam) = v(d^2 y F_{a+1}, lam) = 0."""
    d, y = family_pairs(A, D)
    m = d * d * y
    # e = detection exponent.  DMS Cor. 4.4 detects the window [a, a+w) by (X/phi^{a+w}, X/phi^{a+w+1}): the correct choice is
    # e = a + w (the top).  Version 1.0 of B2 used e = a (the bottom); both are run below.
    e = a if e is None else e
    Fa, Fa1 = np.int64(FIB[e - 2]), np.int64(FIB[e - 1])
    sel = (low_part(m * Fa, lam) == 0) & (low_part(m * Fa1, lam) == 0)
    one = (low_part(m * Fa, lam) == 0).mean()
    idx = np.nonzero(sel)[0]
    k = np.arange(Bs, dtype=np.int64)
    out = []
    for i in idx[:nshow]:
        dd, yy = int(d[i]), int(y[i])
        for a1 in range(A + 1, 2 * A):
            if np.gcd(a1, dd) == 1 and a1 + dd * yy <= 2 * A:
                break
        za = window_zero(k * (a1 * dd), a, w); zg = window_zero(k * ((a1 + dd * yy) * dd), a, w)
        pa, pg, pj = za.mean(), zg.mean(), (za & zg).mean()
        out.append(pj / (pa * pg))
    print(f"A4  window-locked pairs (both detection coordinates of d^2 y within ~gamma^-{lam} of 0), window [{a},{a+w}), detection exponent {e}{' (top, correct)' if e == a + w else ' (bottom, as in B2 v1.0)'}, "
          f"A = 2^{int(np.log2(A))}, D = 2^{int(np.log2(D))}: {len(idx)} of {len(m)} pairs "
          f"(one coordinate: fraction {one:.5f}, exp {GAM**(2-lam):.5f}; both: {len(idx)/len(m):.6f}, exp ~{GAM**(2*(2-lam)):.6f});"
          f" joint/product: " + ", ".join(f"{v:.2f}" for v in out))


if __name__ == "__main__":
    rng = np.random.default_rng(7)
    A4(A=2 ** 14, D=2 ** 7, Bs=2 ** 13, a=14, w=3, lam=8, rng=rng)
    A4(A=2 ** 14, D=2 ** 9, Bs=2 ** 13, a=14, w=3, lam=8, rng=rng)
    A4(A=2 ** 16, D=2 ** 8, Bs=2 ** 13, a=14, w=3, lam=10, rng=rng)
    A4(A=2 ** 14, D=2 ** 7, Bs=2 ** 13, a=14, w=3, lam=8, rng=rng, e=17)
    A4(A=2 ** 14, D=2 ** 9, Bs=2 ** 13, a=14, w=3, lam=8, rng=rng, e=17)
    A4(A=2 ** 16, D=2 ** 8, Bs=2 ** 13, a=14, w=3, lam=10, rng=rng, e=17)
