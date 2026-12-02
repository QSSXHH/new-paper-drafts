# ps_probe.py -- numerical probe (sanity check only, not part of any proof).  Run: python -I ps_probe.py 1e9 > ps_probe_1e9.log
# For several c, count primes p <= X of the form floor(n^c) and the sum of t(p),
# t = Thue-Morse (+1/-1).  Also the classical floor-sum main term and, for
# comparison, the Thue-Morse sum over all primes p <= X.
# c is taken as the exact rational Fraction(str(c)) = num/den.  floor(n^c) is
# computed in float64; whenever the fractional part is within 1e-4 of an
# integer it is recomputed exactly: floor(n^c) = max{k : k^den <= n^num}.
# Memory: sieve of size X bytes (X = 2e8 -> 200 MB) plus chunks of <= 1e7.
import sys, time, math
import numpy as np
from fractions import Fraction

X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 200_000_000
CS = [1.05, 1.1, 1.15, 1.2, 1.5, 1.9]

def sieve(n):
    s = np.ones(n + 1, dtype=np.bool_)
    s[:2] = False
    s[4::2] = False
    for p in range(3, int(n ** 0.5) + 1, 2):
        if s[p]:
            s[p * p::2 * p] = False
    return s

def tm(a):
    # (-1)^{s_2(a)} for uint64 array a
    a = a.astype(np.uint64)
    v = a.copy()
    v ^= v >> np.uint64(32)
    v ^= v >> np.uint64(16)
    v ^= v >> np.uint64(8)
    v ^= v >> np.uint64(4)
    v ^= v >> np.uint64(2)
    v ^= v >> np.uint64(1)
    return 1 - 2 * (v & np.uint64(1)).astype(np.int64)

t0 = time.time()
S = sieve(X)
print(f"X = {X:.3e}; sieve done in {time.time()-t0:.1f}s; pi(X) = {int(S.sum())}")

# Thue-Morse over all primes up to X (reference)
tot = 0
CH = 10_000_000
for lo in range(0, X + 1, CH):
    hi = min(X + 1, lo + CH)
    idx = np.nonzero(S[lo:hi])[0].astype(np.uint64) + np.uint64(lo)
    tot += int(tm(idx).sum())
print(f"all primes: sum t(p) = {tot}  (ratio to pi(X): {tot/int(S.sum()):+.5f})")

for c in CS:
    gam = 1.0 / c
    nmax = int((X + 1) ** gam) + 2
    cnt = 0; tsum = 0; nfix = 0; nps = 0
    for lo in range(1, nmax + 1, CH):
        hi = min(nmax + 1, lo + CH)
        n = np.arange(lo, hi, dtype=np.float64)
        y = np.exp(c * np.log(n))
        m = np.floor(y)
        # rare near-integer cases: recompute exactly
        frac = y - m
        bad = np.nonzero((frac < 1e-4) | (frac > 1 - 1e-4))[0]
        m = m.astype(np.int64)
        for i in bad:
            nn = int(lo + i)
            # exact floor of nn^c with c = a/b rational given by decimal string
            fr = Fraction(str(c)); num, den = fr.numerator, fr.denominator
            # floor(nn^(num/den)) = largest k with k^den <= nn^num
            k = int(m[i]) + 1
            while k ** den > nn ** num:
                k -= 1
            while (k + 1) ** den <= nn ** num:
                k += 1
            if k != m[i]:
                nfix += 1
            m[i] = k
        keep = m <= X
        m = m[keep]
        nps += m.size
        pr = S[m]
        mp = m[pr]
        cnt += mp.size
        tsum += int(tm(mp.astype(np.uint64)).sum())
    main = X ** gam / math.log(X)
    print(f"c = {c:5.2f}: #PS terms <= X = {nps}, #PS primes = {cnt}, x^gamma/log x = {main:.0f}, "
          f"sum t(p) = {tsum:+d}, ratio = {tsum/max(cnt,1):+.5f}, sqrt(count) = {math.sqrt(cnt):.0f}, floor fixes = {nfix}")
print(f"total time {time.time()-t0:.1f}s")
