"""Task 17 (V7): numerical checks for the internal draft zeck_goldbach.tex.
Conventions: F_0 = 0, F_1 = 1, F_2 = 1, F_3 = 2, ...; digits delta_i(n), i >= 2;  FIBS[i] = F_i.
[P1] Lemma 3.2: H_lam(n) := sum_{i >= lam} delta_i(n) F_i equals max(Z_lam cap [0, n]), Z_lam = {y : delta_i(y) = 0, 2 <= i < lam};
     consecutive elements of Z_lam differ by >= F_{lam-1}.
[P2] Lemma 3.3: along the reflected progression n = N - p(m + r): every carry-exceptional m has (N - p(m+r), N - pm] cap Z_lam != {},
     and #{such m} <= r (p (K + r) / F_{lam-1} + 1).
[P3] DMS Lemma 4.1 (as transcribed in the draft): {n gamma} in A_lam(v(n, lam)) + Z, 50-digit arithmetic; and the reflected form
     {N gamma - n gamma} in A_lam(v(N - n, lam)) + Z.
[P4] Type II comparison: B = (1/(M1 M)) sum_{M1 < p <= 2M1} |sum_{M < m <= min(2M, X/p, X/q)} e(th (z(N - pm) - z(N - qm)))|
     versus the unreflected z(pm) - z(qm), and versus independent random phases.
[P5] |sum_{p<N} e(th z(N-p))| / pi(N-1) (reflected) versus |sum_{p<N} e(th z(p))| / pi(N-1), N in [2^21, 2^22), several th;
     Gaussian factor exp(-2 pi^2 sigma^2 th^2 log_gamma N), sigma^2 = gamma^3/(gamma^2+1)^3 (DMS Prop. 2.2).
Run: /e/Anaconda/python -I zeck_paper_checks.py > zeck_paper_checks.log
"""
import numpy as np
from mpmath import mp, mpf, sqrt, floor

LB = 22
X = 1 << LB
FIBS = [0, 1]
while FIBS[-1] < 1 << 62:
    FIBS.append(FIBS[-1] + FIBS[-2])
rng = np.random.default_rng(17)


def z_table(M):
    """z(n) for 0 <= n < M; F_i block recursion z(n) = 1 + z(n - F_i) for F_i <= n < F_{i+1}."""
    z = np.zeros(M, dtype=np.int64)
    i = 2
    while FIBS[i] < M:
        lo, hi = FIBS[i], min(FIBS[i + 1], M)
        z[lo:hi] = 1 + z[0:hi - lo]
        i += 1
    return z


def low_part(n, lam):
    """v(n, lam) = sum_{2 <= i < lam} delta_i(n) F_i, vectorised (greedy)."""
    n = np.array(n, dtype=np.int64).copy()
    v = np.zeros_like(n)
    for i in range(len(FIBS) - 1, 1, -1):
        if FIBS[i] > (1 << 62):
            continue
        bit = n >= FIBS[i]
        n = n - bit * FIBS[i]
        if i < lam:
            v = v + bit * FIBS[i]
    return v


def zlam_table(z, lam, M):
    """z_lam(n) = sum_{2 <= i < lam} delta_i(n) = z(v(n, lam))."""
    v = low_part(np.arange(M), lam)
    return z[v]


z = z_table(X)

# [P1] ------------------------------------------------------------------------------------------------------------
print("[P1] Lemma 3.2: high part = largest element of Z_lam below n; gaps of Z_lam")
M1check = FIBS[26]
ns = np.arange(M1check)
for lam in range(3, 15):
    v = low_part(ns, lam)
    H = ns - v
    inZ = (v == 0)
    lastZ = np.maximum.accumulate(np.where(inZ, ns, -1))
    ok = np.array_equal(H, lastZ)
    zs = ns[inZ]
    gaps = np.diff(zs)
    print(f"   lam={lam:2d}: H == max(Z cap [0,n]) for all n < F_26 = {M1check}: {ok};  min gap {gaps.min()}  (F_(lam-1) = {FIBS[lam - 1]})")

# [P2] ------------------------------------------------------------------------------------------------------------
print("[P2] Lemma 3.3 along reflected progressions n = N - p(m + r)")
worst = 0.0
viol = 0
trials = 0
for t in range(400):
    lam = int(rng.integers(6, 18))
    zl = None
    N = int(rng.integers(X // 2, X))
    p = int(rng.integers(2, 400))
    r = int(rng.integers(1, 60))
    K = int(rng.integers(50, 4000))
    m0 = int(rng.integers(1, max(2, N // p - K - r - 1)))
    ms = np.arange(m0, m0 + K)
    ms = ms[N - p * (ms + r) >= 0]
    if len(ms) == 0:
        continue
    a = N - p * (ms + r)
    b = N - p * ms
    va, vb = low_part(a, lam), low_part(b, lam)
    zla, zlb = z[va], z[vb]
    exc = (z[b] - z[a]) != (zlb - zla)
    # does (a, b] contain an element of Z_lam?  equivalently high parts differ
    meet = (a - va) != (b - vb)
    viol += int(np.sum(exc & ~meet))
    bound = r * (p * (len(ms) + r) / FIBS[lam - 1] + 1)
    worst = max(worst, meet.sum() / bound)
    trials += 1
print(f"   {trials} random (N, p, r, lam, K): exceptional but no Z_lam crossing: {viol} cases;  max count/bound = {worst:.3f}")

# [P3] ------------------------------------------------------------------------------------------------------------
print("[P3] DMS Lemma 4.1 transcription and its reflected form (50 digits)")
mp.dps = 50
g = (1 + sqrt(5)) / 2


def in_A(x, lam, u):
    """x in A_lam(u) + Z ?  A_lam(u) = u g + (-1)^lam * (-g^{-(lam-1)}, g^{-lam}) if u < F_{lam-1},
       u g + (-1)^lam * (-g^{-(lam+1)}, g^{-lam}) if F_{lam-1} <= u < F_lam."""
    lo, hi = (-g ** (-(lam - 1)), g ** (-lam)) if u < FIBS[lam - 1] else (-g ** (-(lam + 1)), g ** (-lam))
    if lam % 2 == 1:
        lo, hi = -hi, -lo
    y = x - u * g - lo
    y = y - floor(y)
    return 0 < y < (hi - lo)


def v_int(n, lam):
    v = 0
    for i in range(len(FIBS) - 1, 1, -1):
        if n >= FIBS[i]:
            n -= FIBS[i]
            if i < lam:
                v += FIBS[i]
    return v


bad1 = bad2 = 0
cnt = 0
for t in range(3000):
    lam = int(rng.integers(2, 30))
    n = int(rng.integers(0, 10 ** 12))
    N = n + int(rng.integers(0, 10 ** 12))
    if not in_A(n * g, lam, v_int(n, lam)):
        bad1 += 1
    if not in_A(N * g - n * g, lam, v_int(N - n, lam)):
        bad2 += 1
    cnt += 1
print(f"   {cnt} random (n, N, lam): Lemma 4.1 failures {bad1}; reflected-form failures {bad2}")

# [P4] ------------------------------------------------------------------------------------------------------------
print("[P4] Type II bilinear sums: reflected vs unreflected vs random phases (th = 1/2 and 1/3)")
for th in (0.5, 1.0 / 3.0):
    for (M, M1) in ((1 << 12, 1 << 7), (1 << 13, 1 << 8), (1 << 14, 1 << 7)):
        res = {"refl": [], "unrefl": [], "random": []}
        for trial in range(6):
            N = int(rng.integers(X // 2, X))
            Xl = N
            q = int(rng.integers(M1 + 1, 2 * M1 + 1))
            for kind in ("refl", "unrefl", "random"):
                tot = 0.0
                for p in range(M1 + 1, 2 * M1 + 1):
                    hi = min(2 * M, Xl // p, Xl // q)
                    if hi <= M:
                        continue
                    m = np.arange(M + 1, hi + 1)
                    if kind == "refl":
                        ph = z[N - p * m] - z[N - q * m]
                        s = np.exp(2j * np.pi * th * ph).sum()
                    elif kind == "unrefl":
                        ph = z[p * m] - z[q * m]
                        s = np.exp(2j * np.pi * th * ph).sum()
                    else:
                        s = np.exp(2j * np.pi * rng.random(len(m))).sum()
                    tot += abs(s)
                res[kind].append(tot / (M1 * M))
        print(f"   th={th:.3f} M=2^{M.bit_length() - 1} M1=2^{M1.bit_length() - 1}: mean B  refl {np.mean(res['refl']):.4f}"
              f"  unrefl {np.mean(res['unrefl']):.4f}  random {np.mean(res['random']):.4f}")

# [P5] ------------------------------------------------------------------------------------------------------------
print("[P5] |sum_{p<N} e(th z(N-p))| / pi(N-1) vs |sum_{p<N} e(th z(p))| / pi(N-1), N in [2^21, 2^22)")
sieve = np.ones(X, dtype=bool)
sieve[:2] = False
for i in range(2, int(X ** 0.5) + 1):
    if sieve[i]:
        sieve[i * i::i] = False
P = sieve.astype(np.float64)
pi = np.cumsum(P)
Lf = 1 << (LB + 1)
fP = np.fft.fft(P, Lf)
Ns = np.arange(1 << 21, X)
gam = (1 + 5 ** 0.5) / 2
sig2 = gam ** 3 / (gam ** 2 + 1) ** 3
Lg = np.log(X) / np.log(gam)
for th in (0.5, 1.0 / 3.0, 0.25, 0.1, 0.05):
    E = np.exp(2j * np.pi * th * z)
    E[0] = 0.0                                   # p < N  <=>  N - p >= 1
    conv = np.fft.ifft(fP * np.fft.fft(E, Lf))[:X]
    refl = np.abs(conv[Ns]) / pi[Ns - 1]
    un = np.abs(np.cumsum(P * np.exp(2j * np.pi * th * z)))
    unr = un[Ns - 1] / pi[Ns - 1]
    gauss = np.exp(-2 * np.pi ** 2 * sig2 * th ** 2 * Lg)
    print(f"   th={th:.3f}: reflected mean {refl.mean():.4f} max {refl.max():.4f} | unreflected mean {unr.mean():.4f}"
          f" max {unr.max():.4f} | Gaussian factor at N=2^22: {gauss:.4f} | 1/sqrt(pi(2^22)) = {1 / np.sqrt(pi[-1]):.4f}")
