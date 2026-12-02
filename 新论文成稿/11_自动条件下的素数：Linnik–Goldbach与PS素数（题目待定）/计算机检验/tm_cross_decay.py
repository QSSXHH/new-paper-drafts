# tm_cross_decay.py -- decay in K of the Thue--Morse cross term along Linnik shifts:
# c_K(N) = sum_{k in [1,L]^K} sum_{p+p'=n_k} t(p)t(p') / sum_k #{p+p'=n_k},  n_k = N - 2^{k_1} - ... - 2^{k_K}, L = M-4.
# Evidence only.  Run: python -I tm_cross_decay.py 20 > tm_cross_decay_M20.log  (and 18)
import sys, itertools, random
M = int(sys.argv[1]) if len(sys.argv) > 1 else 20
X = 1 << M
isp = bytearray([1]) * (X + 1); isp[0] = isp[1] = 0
for i in range(2, int(X ** 0.5) + 1):
    if isp[i]: isp[i*i::i] = bytearray(len(range(i*i, X + 1, i)))
primes = [p for p in range(3, X + 1) if isp[p]]
tv = {p: 1 - 2 * (p.bit_count() & 1) for p in primes}
cache = {}
def CR(n):
    if n in cache: return cache[n]
    c = r = 0
    for p in primes:
        if p >= n - 2: break
        q = n - p
        if isp[q]:
            r += 1; c += tv[p] * tv[q]
    cache[n] = (c, r); return c, r
L = M - 4   # powers 2^1..2^L, sum of three < N/4
def cK(N, K):
    C = R = 0
    for ks in itertools.product(range(1, L + 1), repeat=K):
        n = N - sum(1 << k for k in ks)
        c, r = CR(n); C += c; R += r
    return C / R
random.seed(7)
Ns = [("2^M", X), ("2^M-2", X - 2), ("1.5*2^M", 3 << (M - 1)) if False else ("2^M - 2^(M-2)", X - (1 << (M - 2))),
      ("random", (random.randrange(X // 2, X) & ~1)), ("random", (random.randrange(X // 2, X) & ~1))]
print(f"# M={M}, L={L}")
for name, N in Ns:
    c0, r0 = CR(N)
    row = [f"{name:14s} N={N:8d}  c_0={c0/r0:+.4f}"]
    for K in (1, 2, 3):
        row.append(f"c_{K}={cK(N, K):+.4f}")
    print("  ".join(row), flush=True)
