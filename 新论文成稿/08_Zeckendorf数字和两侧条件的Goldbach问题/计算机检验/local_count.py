# local_count.py -- numerical illustration of Corollary 8.10 (m = 2): X_N(a, a') / N -> 1/8 for every even N (not used in any proof).
# X_N(a, a') = #{0 < n < N, n odd : z(n) = a, z(N - n) = a' (mod 2)}.
# (1) X_N(a,a')/N along N = F_k - 1 and N = F_k (k = 14, 18, 22, 26, 29, made even) and three random even N;
# (2) the minimum of min_(a,a') X_N(a,a')/N over all even N in [1000, 2^14).
# Run (numpy): python -I local_count.py > local_count.log
import numpy as np

F = [1, 2]
while F[-1] < 10 ** 8:
    F.append(F[-1] + F[-2])
NMAX = 1 << 22
zz = [0] * (NMAX + 1)
fi = 0
for n in range(1, NMAX + 1):
    while F[fi + 1] <= n:
        fi += 1
    zz[n] = 1 + zz[n - F[fi]]
z = np.array(zz, dtype=np.int8) & 1
rng = np.random.default_rng(5)
Ns = [F[k] - 1 - ((F[k] - 1) % 2) for k in (14, 18, 22, 26, 29)] + [F[k] + (F[k] % 2) for k in (14, 18, 22, 26, 29)]
Ns += [int(x) * 2 for x in rng.integers(F[27] // 2, NMAX // 2, 3)]
print("(1) N (F_k - 1, F_k for k = 14, 18, 22, 26, 29, then three random even N), X_N(a,a')/N for (a,a') = (0,0),(0,1),(1,0),(1,1); "
      "max |X_N/N - 1/8|")
for N in Ns:
    n = np.arange(1, N, 2)
    a, b = z[n], z[N - n]
    X = [int(((a == i) & (b == j)).sum()) for i in (0, 1) for j in (0, 1)]
    print("%9d  %s  max dev %.4f" % (N, " ".join("%.4f" % (x / N) for x in X), max(abs(x / N - 0.125) for x in X)))
worst = (1.0, None)
for N in range(1000, 1 << 14, 2):
    n = np.arange(1, N, 2)
    a, b = z[n], z[N - n]
    m = min(int(((a == i) & (b == j)).sum()) for i in (0, 1) for j in (0, 1))
    if m / N < worst[0]:
        worst = (m / N, N)
print("(2) min over even N in [1000, 2^14) of min_(a,a') X_N(a,a')/N = %.4f at N = %d (1/9 = %.4f)" % (worst[0], worst[1], 1 / 9))
