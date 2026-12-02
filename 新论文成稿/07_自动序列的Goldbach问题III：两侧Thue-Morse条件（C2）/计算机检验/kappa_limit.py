# Task 31: limit constant kappa = -int_0^1 (phi(x)-m) log x dx for N = 3*2^k, 5*2^k (second-order term of the log weight).
# kappa_N -> kappa with an O(1/log N) correction; here kappa* = (1/N) sum_{a odd<N} 2 (g(a)-m_N) (-log(a/N)), exact t-values (int64).
import numpy as np, math
def tm(n):
    n = np.asarray(n, dtype=np.int64); s = np.zeros_like(n); m = n.copy()
    while np.any(m): s ^= (m & 1); m >>= 1
    return (1 - 2 * s).astype(np.int64)
for base in (3, 5):
    for k in range(14, 25, 2):
        N = base * 2 ** k
        a = np.arange(1, N, 2, dtype=np.int64)
        g = tm(a) * tm(N - a); mN = g.mean()
        ks = float(np.sum(2.0 * (g - mN) * (-np.log(a / N)))) / N
        print(f"N={base}*2^{k}: m_N={mN:+.6f} kappa*={ks:+.6f}")
