# X1 task 20: ranking of |m_N| (TM integer model, odd a) outside N = 2^K, with exact rationals via integer transfer matrices
import sys
from fractions import Fraction
def S_exact(N):
    # signed sum over odd a in [1, N-1]... (a = N excluded automatically since N even -> a odd < N); integer arithmetic
    D = []
    n = N
    while n: D.append(n & 1); n >>= 1
    v0, v1 = 1, 0
    for i, Ni in enumerate(D):
        n0 = n1 = 0
        for c, val in ((0, v0), (1, v1)):
            if val == 0: continue
            for ai in ((1,) if i == 0 else (0, 1)):
                c2 = 1 if ai + c > Ni else 0
                if c2: n1 -= val
                else: n0 += val
        v0, v1 = n0, n1
    return v0
res = []
for N in range(4, 1 << 21, 2):
    if N & (N - 1) == 0: continue
    S = S_exact(N); m = Fraction(S, N // 2) * (-1) ** bin(N).count('1')
    res.append((abs(m), N, m))
res.sort(reverse=True)
seen = set(); shown = 0
print("largest |m_N| for even N < 2^21, N not a power of 2 (grouped by odd part):")
for am, N, m in res:
    odd = N
    while odd % 2 == 0: odd //= 2
    if odd in seen: continue
    seen.add(odd); shown += 1
    print("   odd part %7d (N=%d=%s): |m_N| = %s = %.6f" % (odd, N, bin(N)[2:], am, float(am)))
    if shown >= 30: break
# dependence on the power of 2 for a fixed odd part
print("\nfixed odd parts, |m_{o*2^j}| for j=1..12:")
for o in (3, 5, 7, 9, 11, 13, 15, 17, 21, 33, 65):
    vals = []
    for j in range(1, 13):
        N = o << j; vals.append(float(abs(Fraction(S_exact(N), N // 2))))
    print("   o=%3d: %s" % (o, " ".join("%.4f" % v for v in vals)))
