# X1 task6: count primes p in (Q, 1.5Q), Q = 3^m, with the tail condition:
#   -1/(2p) mod 3^k has ternary digits in {0,1}   (last k digits of the period of 1/p legal)
# compare with expected  pi(interval) * 2^{k-1} / phi(3^k).
import numpy as np, sys
m = int(sys.argv[1]) if len(sys.argv) > 1 else 15
Q = 3**m; X = (3*Q)//2
sieve = np.ones(X + 1, dtype=bool); sieve[:2] = False
for i in range(2, int(X**0.5) + 1):
    if sieve[i]: sieve[i*i::i] = False
P = np.nonzero(sieve)[0]; P = P[(P > Q) & (P < X)]
print("m=%d Q=%d primes in (Q,1.5Q): %d" % (m, Q, len(P)))
def digits01(r, k):
    ok = np.ones(len(r), dtype=bool)
    rr = r.copy()
    for _ in range(k):
        ok &= (rr % 3) != 2
        rr //= 3
    return ok
for k in range(2, 14):
    q = 3**k
    inv = np.array([pow(int(2*p), -1, q) for p in P], dtype=np.int64)
    r = (-inv) % q
    cnt = int(digits01(r, k).sum())
    exp = len(P) * 2**(k-1) / (2 * 3**(k-1))
    print("k=%2d beta=k/m=%.3f  count=%7d  expected=%9.1f  ratio=%.4f" % (k, k/m, cnt, exp, cnt/exp))
    sys.stdout.flush()
