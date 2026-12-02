# zeck_B2_checks.py -- V7 task 56: numerics for Lemma B2 (integers only).  INTERNAL.
# Usage: python -I zeck_B2_checks.py > zeck_B2_checks.log
#   N1 (a) in the middle window range D^{1/2} <= F_a <= D: |K(alpha) ∩ K(gamma)| against p(alpha) p(gamma).
#   N2 (b) along k in K(alpha) ∩ K(gamma): joint law of the lowest Zeckendorf digit patterns v(k alpha, l), v(k gamma, l), against
#          the product of the arc measures |A_l(u)| (DMS Lemma 4.1: gamma^{2-l} for u < F_{l-1}, gamma^{1-l} otherwise).
#   N3 (c) along n < N: the same joint law for (n alpha, n gamma), including locked pairs (small y).
import numpy as np

FIB = [1, 2]
while FIB[-1] < 2 ** 62:
    FIB.append(FIB[-1] + FIB[-2])
FIB = FIB[:-1]
PHI = (1 + 5 ** 0.5) / 2            # only used for the reference arc measures, never for digits


def digits_window_zero_and_low(X, a, w, l):
    """Return (window_zero: digits [a,a+w) all 0, low: v(X, l) = sum_{2<=i<l} delta_i F_i) for an int64 array X."""
    X = X.copy()
    ok = np.ones(X.shape, dtype=bool)
    low = np.zeros(X.shape, dtype=np.int64)
    for idx in range(len(FIB) - 1, -1, -1):
        F = np.int64(FIB[idx])
        m = X >= F
        i = idx + 2
        if a <= i < a + w:
            ok &= ~m
        if i < l:
            low += F * m
        X -= F * m
    return ok, low


def arc_measure(l):
    Fl, Fl1 = FIB[l - 2], FIB[l - 3]           # F_l, F_{l-1}
    meas = np.array([PHI ** (2 - l) if u < Fl1 else PHI ** (1 - l) for u in range(Fl)])
    return meas / meas.sum()


def family_member(A, D, rng, ymax=None):
    while True:
        d = int(rng.integers(D, 2 * D)) | 1
        a1 = int(rng.integers(A + 1, 2 * A))
        if np.gcd(a1, d) == 1:
            break
    ym = A // d if ymax is None else ymax
    y = int(rng.integers(1, max(2, ym + 1)))
    a2 = a1 + d * y
    if not (A < a2 <= 2 * A):
        a2 = a1 - d * y
        y = -y
    return d, a1, a2, y


def N1(A, D, Bs, windows, nfam, rng):
    k = np.arange(Bs, dtype=np.int64)
    print(f"N1  middle windows: A = {A}, D = {D} (D^1/2 = {D**0.5:.1f}), B_s = {Bs}, {nfam} family members")
    for (a, w) in windows:
        r = []
        for _ in range(nfam):
            d, a1, a2, y = family_member(A, D, rng)
            za, _ = digits_window_zero_and_low(k * (a1 * d), a, w, 2)
            zg, _ = digits_window_zero_and_low(k * (a2 * d), a, w, 2)
            pa, pg, pj = za.mean(), zg.mean(), (za & zg).mean()
            r.append(pj / (pa * pg))
        r = np.array(r)
        print(f"    window [{a},{a+w}), F_a = {FIB[a-2]} ({'middle' if D**0.5 <= FIB[a-2] <= D else 'outside middle'}):"
              f"  joint/product median {np.median(r):.3f}, min {r.min():.3f}, max {r.max():.3f}")


def joint_dev(lowa, lowg, l):
    meas = arc_measure(l)
    Fl = FIB[l - 2]
    cnt = np.zeros((Fl, Fl))
    np.add.at(cnt, (lowa, lowg), 1)
    cnt /= cnt.sum()
    return np.abs(cnt - np.outer(meas, meas)).max(), np.outer(meas, meas).min()


def N2(A, D, Bs, a, w, l, nfam, rng):
    k = np.arange(Bs, dtype=np.int64)
    print(f"N2  along K(alpha) ∩ K(gamma): window [{a},{a+w}), low digits [2,{l}) ({FIB[l-2]} patterns per form), B_s = {Bs}")
    devs = []
    for _ in range(nfam):
        d, a1, a2, y = family_member(A, D, rng)
        za, la = digits_window_zero_and_low(k * (a1 * d), a, w, l)
        zg, lg = digits_window_zero_and_low(k * (a2 * d), a, w, l)
        sel = za & zg
        dev, mmin = joint_dev(la[sel], lg[sel], l)
        devs.append((dev, sel.sum()))
    devs = np.array(devs)
    print(f"    {nfam} members: |K| from {int(devs[:,1].min())} to {int(devs[:,1].max())};"
          f" max |joint - product of arc measures|: median {np.median(devs[:,0]):.4f}, max {devs[:,0].max():.4f}"
          f" (smallest cell {mmin:.4f}; sampling sd ~ {np.sqrt(mmin/devs[:,1].min()):.4f})")


def N3(A, D, N, l, nfam, rng, ymax=None, label=""):
    n = np.arange(N, dtype=np.int64)
    devs = []
    for _ in range(nfam):
        d, a1, a2, y = family_member(A, D, rng, ymax)
        _, la = digits_window_zero_and_low(n * (a1 * d), 200, 1, l)
        _, lg = digits_window_zero_and_low(n * (a2 * d), 200, 1, l)
        dev, mmin = joint_dev(la, lg, l)
        devs.append(dev)
    devs = np.array(devs)
    print(f"N3  {label}: n < N = {N}, low digits [2,{l}): max |joint - product|: median {np.median(devs):.4f}, max {devs.max():.4f}"
          f" (smallest cell {mmin:.4f}; sampling sd ~ {np.sqrt(mmin/N):.4f})")


if __name__ == "__main__":
    rng = np.random.default_rng(20261130)
    N1(A=4096, D=512, Bs=2 ** 16, windows=[(9, 3), (11, 3), (13, 3), (15, 3)], nfam=40, rng=rng)
    N1(A=2 ** 14, D=2 ** 11, Bs=2 ** 15, windows=[(10, 3), (12, 3), (14, 3), (16, 3)], nfam=30, rng=rng)
    N2(A=4096, D=512, Bs=2 ** 17, a=16, w=4, l=6, nfam=20, rng=rng)
    N2(A=4096, D=512, Bs=2 ** 17, a=11, w=3, l=6, nfam=20, rng=rng)
    N3(A=4096, D=512, N=2 ** 16, l=7, nfam=30, rng=rng, label="generic y")
    N3(A=4096, D=512, N=2 ** 16, l=7, nfam=30, rng=rng, ymax=1, label="locked y = +-1")
