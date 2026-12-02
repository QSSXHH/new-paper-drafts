# kappa_dist.py -- distribution of the Zeckendorf "carry loss" kappa(n, N-n) = z(n) + z(N-n) - z(N) >= 0 over odd n < N (task 22).
# For even N and w = 2 the two-sided local count with z(n) = a, z(N-n) = a' (mod m) is governed by the joint law of (z(n), kappa).
# Exact integer counts. Run: python -I kappa_dist.py Xmax
import sys
import random

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
X = int(sys.argv[1]) if len(sys.argv) > 1 else 1500000
F = [1, 2]
while F[-1] <= X:
    F.append(F[-1] + F[-2])
z = bytearray(X + 1)
k = 0
for n in range(1, X + 1):
    while k + 1 < len(F) and F[k + 1] <= n:
        k += 1
    z[n] = z[n - F[k]] + 1


def kdist(N):
    d = {}
    zN = z[N]
    for n in range(1, N, 2):
        kap = z[n] + z[N - n] - zN
        d[kap] = d.get(kap, 0) + 1
    return d


def show(label, N):
    d = kdist(N)
    tot = sum(d.values())
    mean = sum(k * v for k, v in d.items()) / tot
    var = sum(k * k * v for k, v in d.items()) / tot - mean * mean
    top = " ".join("%d:%.3f" % (k, d[k] / tot) for k in sorted(d) if k <= 12)
    print("%-10s N=%-8d z(N)=%-3d min kappa=%d mean=%.3f var=%.3f | %s" % (label, N, z[N], min(d), mean, var, top))


for i in range(8, len(F)):
    for e in (-1, 0, 1):
        N = F[i] + e
        if N % 2 == 0 and N <= X:
            show("F%+d" % e, N)
random.seed(1)
for _ in range(6):
    N = random.randrange(X // 4, X) & ~1
    show("random", N)
