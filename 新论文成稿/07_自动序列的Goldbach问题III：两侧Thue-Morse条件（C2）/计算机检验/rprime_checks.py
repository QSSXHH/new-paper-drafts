# Task 38 (Rprime): exact checks, int64.
# (1) For N = o*2^j (o odd), every odd a < N:  t(a) t(N-a) = (-1)^{j+1} F_o(floor(a/2^j)),  F_o(u) = t(u) t(o-1-u).
# (2) Sign lemma: for every odd o >= 3, both values of F_o occur at least (o-1)/4 times, i.e. |c(o-1)| <= (o+1)/2,
#     where c(n) = sum_{u+v=n} t(u)t(v) = sum_u F_{n+1}(u). Recursion c(2n+1) = -2c(n), c(2n) = c(n)+c(n-1), c(0) = 1 (checked directly).
# (3) Two-sided prime counts for a few N = o*2^j < 2^25 against (1/4) sum_u (1 + eps1 eps2 (-1)^{j+1} F(u)) li(I_u).
import numpy as np, random, math
def tm(x):
    x = np.asarray(x, dtype=np.int64); s = np.zeros_like(x); m = x.copy()
    while np.any(m): s ^= (m & 1); m >>= 1
    return (1 - 2 * s).astype(np.int64)
random.seed(38); bad = 0; tot = 0
for _ in range(60):
    j = random.randint(1, 12); o = random.randrange(3, 2 ** random.randint(2, 10), 2); N = o << j
    a = np.arange(1, N, 2, dtype=np.int64)
    lhs = tm(a) * tm(N - a); u = a >> j
    rhs = (-1) ** (j + 1) * tm(u) * tm(o - 1 - u)
    bad += int(np.sum(lhs != rhs)); tot += a.size
print(f"(1) reduction identity for N = o*2^j: {tot} odd a over 60 random (o, j): mismatches {bad}")
M = 2 ** 22
c = np.zeros(M, dtype=np.int64); c[0] = 1
for n in range(1, M):
    c[n] = -2 * c[(n - 1) // 2] if n % 2 else c[n // 2] + c[n // 2 - 1]
T = tm(np.arange(4096)); badc = 0
for n in range(0, 2000):
    badc += int(np.sum(T[:n + 1] * T[n::-1]) != c[n])
o = np.arange(3, M + 1, 2, dtype=np.int64); cv = np.abs(c[o - 1])
ratio = (o - cv) / 2 / ((o - 1) / 4)
k = int(np.argmin(ratio))
print(f"(2) recursion vs direct for n < 2000: mismatches {badc}")
print(f"    sign lemma for all odd 3 <= o <= 2^22: min of min(#+,#-)/((o-1)/4) = {ratio[k]:.4f} at o = {o[k]}; "
      f"max |mean F_o| = {float(np.max(cv / o)):.4f}; on (2^21, 2^22]: max {float(np.max((cv / o)[o > 2 ** 21])):.4f}, mean {float(np.mean((cv / o)[o > 2 ** 21])):.4f}")
L = 2 ** 25
sieve = np.ones(L, dtype=bool); sieve[:2] = False
for p in range(2, int(L ** 0.5) + 1):
    if sieve[p]: sieve[p * p::p] = False
primes = np.nonzero(sieve)[0].astype(np.int64)
def li_int(a, b):
    xs = np.linspace(max(a, 2.0), b, 401); y = 1 / np.log(xs); return float(np.sum((y[1:] + y[:-1]) / 2 * np.diff(xs)))
cases = [(2 ** 5 + 1, 19), (2 ** 5 - 1, 19), (2 ** 3 + 1, 21), (0, 13), (0, 12)]
for (o, j) in cases:
    if o == 0: o = random.randrange(2 ** 10 + 1, 2 ** 11, 2)
    N = o << j; K = N.bit_length(); s = (-1) ** (j + 1)
    p = primes[(primes < N) & (primes > 2)]; tp = tm(p); tq = tm(N - p)
    u = np.arange(o, dtype=np.int64); F = tm(u) * tm(o - 1 - u)
    liI = np.array([li_int(k * 2 ** j, (k + 1) * 2 ** j) for k in range(o)])
    out = []
    for e1 in (1, -1):
        for e2 in (1, -1):
            cnt = int(np.sum((tp == e1) & (tq == e2)))
            pred = 0.25 * float(np.sum((1 + e1 * e2 * s * F) * liI))
            out.append(f"({e1:+d},{e2:+d}) {cnt}/{pred:.0f}={cnt / pred:.4f}")
    print(f"(3) N = {o}*2^{j} (K={K}, j/K={j / K:.3f}, mean F = {F.mean():+.4f}): " + "; ".join(out))
