"""Task 16 (V7): numerics for z(N - p), Zeckendorf sum of digits.
[1] Locality in the measure sense: fraction of n whose last w digits do NOT determine the last w0 digits of N - n
    (ambiguous classes), as a function of the excess j = w - w0.  Compare with n + h (shift).  Expect ~ phi^{-j}.
[2] #{p < N : z(N - p) == a mod m} / pi(N) for all N < 2^22 (FFT convolution), m = 2, 3; deviations, and dependence on local data
    (N mod 2, 3, 4, 5; z(N) mod 2; last Zeckendorf digits of N).
[3] Correlation sum_{n<X} (-1)^{z(n)} (-1)^n (parity of n vs parity of z).
Run: /e/Anaconda/python -I zeck_goldbach_numerics.py > zeck_goldbach_numerics.log
"""
import numpy as np

LB = 22
X = 1 << LB
FIB = [1, 2]
while FIB[-1] < 4 * X:
    FIB.append(FIB[-1] + FIB[-2])


def z_table(M):
    z = np.zeros(M, dtype=np.int64)
    k = 0
    while k + 1 < len(FIB) and FIB[k] < M:
        lo, hi = FIB[k], min(FIB[k + 1], M)
        z[lo:hi] = 1 + z[0:hi - lo]
        k += 1
    return z


def low_digits_code(n, w):
    """integer code of the lowest w Zeckendorf digits of n (vectorised over numpy arrays)."""
    n = n.copy()
    code = np.zeros_like(n)
    for i in range(len(FIB) - 1, -1, -1):
        bit = (n >= FIB[i])
        n = n - bit * FIB[i]
        if i < w:
            code |= (bit.astype(np.int64) << i)
    return code


z = z_table(X)
rng = np.random.default_rng(16)

# [1] ---------------------------------------------------------------
print("[1] fraction of n in ambiguous classes: last w digits of n do not determine last w0 = 6 digits of the image")
ns = rng.integers(0, X // 2, size=400000)
N = int(rng.integers(X // 2, X))
h = int(rng.integers(1, X // 2))
for name, img in (("N - n", N - ns), ("n + h", ns + h)):
    out = low_digits_code(img, 6)
    row = []
    for j in (0, 2, 4, 6, 8, 10):
        key = low_digits_code(ns, 6 + j)
        # a class is ambiguous if it maps to >1 output codes
        order = np.lexsort((out, key))
        k2, o2 = key[order], out[order]
        first = np.r_[True, k2[1:] != k2[:-1]]
        grp = np.cumsum(first) - 1
        nout = np.zeros(grp[-1] + 1, dtype=np.int64)
        newout = np.r_[True, (k2[1:] != k2[:-1]) | (o2[1:] != o2[:-1])]
        np.add.at(nout, grp, newout.astype(np.int64))
        amb = nout[grp] > 1
        row.append(f"j={j}: {amb.mean():.4f}")
    print(f"   {name}: " + ", ".join(row))
print(f"   (phi^-j for j = 0..10 step 2: {[round(1.6180339887 ** (-j), 4) for j in (0, 2, 4, 6, 8, 10)]})")

# [2] ---------------------------------------------------------------
sieve = np.ones(X, dtype=bool); sieve[:2] = False
for i in range(2, int(X ** 0.5) + 1):
    if sieve[i]:
        sieve[i * i::i] = False
P = sieve.astype(np.float64)
pi = np.cumsum(P)                           # pi[n] = #{p <= n}
L = 1 << (LB + 1)
fP = np.fft.rfft(P, L)
for mmod in (2, 3):
    print(f"[2] m = {mmod}: ratios #{{p<N: z(N-p) == a (m)}} / pi(N-1), N in [2^20, 2^22)")
    for a in range(mmod):
        E = (z % mmod == a).astype(np.float64)
        conv = np.fft.irfft(fP * np.fft.rfft(E, L), L)[:X]
        Ns = np.arange(1 << 20, X)
        cnt = np.rint(conv[Ns]).astype(np.int64)           # sum_{p} P[p] E[N-p], p from 0..N (E[0]: z(0)=0)
        cnt -= (P[Ns] * E[0]).astype(np.int64)             # remove p = N (N - p = 0)
        ratio = cnt / pi[Ns - 1]
        dev = ratio - 1 / mmod
        print(f"   a={a}: mean {ratio.mean():.5f}, min {ratio.min():.5f}, max {ratio.max():.5f}, max|dev| {np.abs(dev).max():.5f}")
        if mmod == 2 and a == 0:
            for q in (2, 3, 4, 5):
                print(f"      by N mod {q}: " + ", ".join(f"{r}:{ratio[Ns % q == r].mean():.5f}" for r in range(q)))
            zN = z[Ns] % 2
            print(f"      by z(N) mod 2: 0:{ratio[zN == 0].mean():.5f}, 1:{ratio[zN == 1].mean():.5f}")
            low = low_digits_code(Ns, 4)
            print("      by last 4 Zeckendorf digits of N: " + ", ".join(f"{c:04b}:{ratio[low == c].mean():.5f}" for c in np.unique(low)))
            # decay of the block-mean deviation
            for lb in range(12, LB):
                blk = np.arange(1 << lb, 1 << (lb + 1))
                cb = np.rint(conv[blk]).astype(np.int64) - (P[blk] * E[0]).astype(np.int64)
                rb = cb / np.maximum(pi[blk - 1], 1)
                print(f"      block 2^{lb}: mean {rb.mean():.5f}, max|dev| {np.abs(rb - 0.5).max():.5f}")

# [3] ---------------------------------------------------------------
n = np.arange(X)
s = ((-1.0) ** z) * ((-1.0) ** n)
print(f"[3] sum_(n<2^22) (-1)^(z(n)+n) = {s.sum():.0f}  (vs sqrt(X) = {X ** 0.5:.0f}, X = {X})")
