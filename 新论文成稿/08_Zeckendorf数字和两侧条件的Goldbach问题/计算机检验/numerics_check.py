# numerics_check.py -- second computation of the numerical observations of Sections 1.3 and 5
# (shares no code with kappa_dist.py, kappa_max.py, prime_pairs.py). numpy, exact integer counts; floating point only
# for the derived statistics (variances, shares, ratios).
#  (i)  kappa_N(n) = z(n) + z(N-n) - z(N) over odd n < N, for even N = F_K - 1, F_K, F_K + 1 (8 <= K <= 30): min, max, variance
#  (ii) prime pairs: G(N) (ordered pairs), local counts Z_N(a, a') (odd n), worst pair, R_{a,a'}(N) for m = 4, 5
# Run: python -I numerics_check.py
import numpy as np

B = 2200000
F = [1, 2]
while F[-1] <= 4 * B:
    F.append(F[-1] + F[-2])
z = np.zeros(B + 1, dtype=np.int64)
for k in range(len(F) - 1):
    lo, hi = F[k], min(F[k + 1], B + 1)
    if lo > B:
        break
    z[lo:hi] = 1 + z[0:hi - lo]

# sieve
isp = np.ones(B + 1, dtype=bool)
isp[:2] = False
for p in range(2, int(B ** 0.5) + 1):
    if isp[p]:
        isp[p * p::p] = False

print("(i) kappa over odd n < N")
for K in range(8, 31):
    for tag, N in (("F_K-1", F[K] - 1), ("F_K", F[K]), ("F_K+1", F[K] + 1)):
        if N % 2 or N > B:
            continue
        n = np.arange(1, N, 2)
        kap = z[n] + z[N - n] - z[N]
        assert kap.min() >= 0
        vals, cnt = np.unique(kap, return_counts=True)
        print("  K=%2d %-6s N=%-8d z(N)=%-3d kappa min %d max %d (max attained %d times) var %.3f" % (
            K, tag, N, z[N], kap.min(), kap.max(), cnt[-1], kap.var()))

print("(ii) prime pairs")
rng = np.random.default_rng(2026)
for m in (4, 5):
    for K in range(20, 31):
        N = F[K] - 1
        if N % 2 or N > B:
            continue
        n = np.arange(1, N, 2)
        za, zb = z[n] % m, z[N - n] % m
        Z = np.zeros((m, m), dtype=np.int64)
        np.add.at(Z, (za, zb), 1)
        pp = isp[n] & isp[N - n]
        G = int(pp.sum()) + (2 if (N >= 4 and isp[2] and isp[N - 2]) else 0)  # n odd covers p odd; p = 2 needs N - 2 prime
        Rm = np.zeros((m, m), dtype=np.int64)
        np.add.at(Rm, (za[pp], zb[pp]), 1)
        a, b = np.unravel_index(np.argmin(Z), Z.shape)
        share = Z[a, b] / Z.sum()
        print("  m=%d K=%d N=%d G=%d worst pair (%d,%d): Z=%d share %.4f predicted %.1f, R=%d, G/m^2=%.1f, R/(G/m^2)=%.3f" % (
            m, K, N, G, a, b, Z[a, b], share, share * G, Rm[a, b], G / m / m, Rm[a, b] / (G / m / m)))
    for N in (1412458, 1049686, 1561336, 2098440):
        n = np.arange(1, N, 2)
        za, zb = z[n] % m, z[N - n] % m
        Z = np.zeros((m, m), dtype=np.int64)
        np.add.at(Z, (za, zb), 1)
        pp = isp[n] & isp[N - n]
        G = int(pp.sum()) + (2 if isp[N - 2] else 0)
        Rm = np.zeros((m, m), dtype=np.int64)
        np.add.at(Rm, (za[pp], zb[pp]), 1)
        a, b = np.unravel_index(np.argmin(Z), Z.shape)
        print("  m=%d random N=%d G=%d worst (%d,%d): Z=%d, R=%d, R/(G/m^2)=%.3f" % (m, N, G, a, b, Z[a, b], Rm[a, b], Rm[a, b] / (G / m / m)))
