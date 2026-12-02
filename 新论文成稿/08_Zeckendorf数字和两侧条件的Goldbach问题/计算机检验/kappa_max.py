# kappa_max.py -- along N = F_K - 1 (alternating Zeckendorf word): the largest carry loss kappa(n, N-n) over odd n, the number of n
# attaining it, and which residue pairs (z(n), z(N-n)) mod m are missed (task 22, item 1). Exact. Run: python -I kappa_max.py Xmax m
import sys

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
X, m = int(sys.argv[1]), int(sys.argv[2])
F = [1, 2]
while F[-1] <= X:
    F.append(F[-1] + F[-2])
z = bytearray(X + 1)
k = 0
for n in range(1, X + 1):
    while k + 1 < len(F) and F[k + 1] <= n:
        k += 1
    z[n] = z[n - F[k]] + 1
for i in range(5, len(F)):
    N = F[i] - 1
    if N % 2 or N > X:
        continue
    zN = z[N]
    kmax, cnt = -1, 0
    seen = set()
    for n in range(1, N, 2):
        kap = z[n] + z[N - n] - zN
        if kap > kmax:
            kmax, cnt = kap, 1
        elif kap == kmax:
            cnt += 1
        seen.add((z[n] % m, z[N - n] % m))
    missed = [(a, b) for a in range(m) for b in range(m) if (a, b) not in seen]
    print("K=%d N=F_K-1=%d z(N)=%d max kappa=%d (attained %d times) missed pairs mod %d: %s" % (i, N, zN, kmax, cnt, m, missed))
