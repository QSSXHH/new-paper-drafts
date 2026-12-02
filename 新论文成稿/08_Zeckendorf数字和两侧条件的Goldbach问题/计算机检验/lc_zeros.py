# lc_zeros.py -- all even N <= X (w = 2) at which some residue pair (a, a') has Z_N(2; a, a') = 0, for the Zeckendorf sum of digits
# mod m on both summands (task 22, item 1). Exact bitset counts. Run: python -I lc_zeros.py m Xmax
import sys
import time

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
m, X = int(sys.argv[1]), int(sys.argv[2])
F = [1, 2]
while F[-1] <= X:
    F.append(F[-1] + F[-2])
z = bytearray(X + 1)
k = 0
for n in range(1, X + 1):
    while k + 1 < len(F) and F[k + 1] <= n:
        k += 1
    z[n] = z[n - F[k]] + 1
M = X
A, Brev = [], []
for a in range(m):
    bits = ["0"] * (M + 1)
    for n in range(1, M + 1, 2):
        if z[n] % m == a:
            bits[M - n] = "1"
    s = "".join(bits)
    A.append(int(s, 2))
    Brev.append(int(s[::-1], 2))


def zeck(N):
    rep, x = [], N
    for i in range(len(F) - 1, -1, -1):
        if F[i] <= x:
            rep.append(i)
            x -= F[i]
    return rep


t0 = time.time()
zeros = []
for N in range(6, X + 1, 2):
    mask = (1 << N) - 1
    sh = M - N
    bad = []
    for a in range(m):
        Aa = A[a] & mask
        for b in range(m):
            if not (Aa & (Brev[b] >> sh)):
                bad.append((a, b))
    if bad:
        zeros.append((N, bad))
print("m=%d X=%d: %d even N with a zero; time %.0fs" % (m, X, len(zeros), time.time() - t0))
for N, bad in zeros[-25:]:
    idx = zeck(N)
    print("  N=%d  Fibonacci indices %s  zero pairs %s" % (N, idx, bad))
