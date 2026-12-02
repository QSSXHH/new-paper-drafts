# Task 26: is the local mean of t(a)t(N-a) (odd a) constant along [0,N)? If not, the main term of sum_{p<N} t(p)t(N-p) is
# sum_p mu_N(p) with a varying local mean, and (K_x) with the constant m_N cannot hold with a power saving at d = 1.
import numpy as np
I64 = np.int64
X = 1 << 21
n = np.arange(X, dtype=I64); s = np.zeros(X, dtype=I64); x = n.copy()
while x.any():
    s += x & 1; x >>= 1
t = np.where(s % 2 == 0, 1, -1).astype(I64)
isp = np.ones(X, dtype=bool); isp[:2] = False
for i in range(2, int(X ** 0.5) + 1):
    if isp[i]:
        isp[i * i::i] = False
for N in (3 * (1 << 19), 5 * (1 << 18), 1500000, 2000000, 1234566, 1048576 + 2 * 12345):
    a = np.arange(1, N, 2, dtype=I64)
    g = t[a] * t[N - a]
    mN = g.mean()
    W = len(a) // 8
    loc = [g[i * W:(i + 1) * W].mean() for i in range(8)]
    P = np.nonzero(isp[:N])[0]; P = P[P > 2]
    gp = t[P] * t[N - P]
    w = 1.0 / np.log(np.maximum(a, 3).astype(float))
    pred = (g * w).sum() / w.sum()
    print("N=%8d m_N=%+.4f ; local means over 8 consecutive blocks of odd a: %s ; prime mean %+.4f ; log-weighted mean %+.4f"
          % (N, mN, " ".join("%+.3f" % v for v in loc), gp.mean(), pred))
