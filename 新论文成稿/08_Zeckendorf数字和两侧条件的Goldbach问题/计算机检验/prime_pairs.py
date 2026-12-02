# prime_pairs.py -- R(N; a, a') = #{(p, p') primes : p + p' = N, z(p) = a, z(p') = a' (mod m)} for the alternating N = F_K - 1 and for
# random even N, compared with the local count Z_N(2; a, a') (task 22, items 1-2). Exact integer counts. Run: python -I prime_pairs.py X m
import sys
import random

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
X, m = int(sys.argv[1]), int(sys.argv[2])
sieve = bytearray([1]) * (X + 1)
sieve[0] = sieve[1] = 0
for i in range(2, int(X ** 0.5) + 1):
    if sieve[i]:
        sieve[i * i::i] = bytearray(len(range(i * i, X + 1, i)))
F = [1, 2]
while F[-1] <= X:
    F.append(F[-1] + F[-2])
z = bytearray(X + 1)
k = 0
for n in range(1, X + 1):
    while k + 1 < len(F) and F[k + 1] <= n:
        k += 1
    z[n] = z[n - F[k]] + 1


def table(N):
    R = [[0] * m for _ in range(m)]
    Z = [[0] * m for _ in range(m)]
    for n in range(1, N, 2):
        a, b = z[n] % m, z[N - n] % m
        Z[a][b] += 1
        if sieve[n] and sieve[N - n]:
            R[a][b] += 1
    return R, Z


def report(label, N):
    R, Z = table(N)
    totR, totZ = sum(map(sum, R)), sum(map(sum, Z))
    worst = min(((Z[a][b], R[a][b], a, b) for a in range(m) for b in range(m)))
    print("%-8s N=%-8d R_total=%-6d  worst pair (a,a')=(%d,%d): Z=%d (share %.4f of %.4f), R=%d (expected R_total/m^2 = %.1f)"
          % (label, N, totR, worst[2], worst[3], worst[0], worst[0] / totZ, 1 / m / m, worst[1], totR / m / m))


for i in range(20, len(F)):
    N = F[i] - 1
    if N % 2 == 0 and N <= X:
        report("F_K-1", N)
random.seed(7)
for _ in range(4):
    report("random", random.randrange(X // 3, X) & ~1)
