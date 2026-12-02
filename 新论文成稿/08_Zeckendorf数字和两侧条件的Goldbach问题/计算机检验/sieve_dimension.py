# sieve_dimension.py -- the constant K of Lemma 9.4: K = sup over 2 <= w1 < w2 of prod_{w1<=p<w2, p odd} (1-2/p)^{-1} / (log w2/log w1)^2
# (g(p) <= 2/p; the sieving primes are odd). w1, w2 are real: for fixed primes in [w1, w2) the ratio is largest when w1 is the
# smallest such prime p_i and w2 -> p_j^+ (just above the largest such prime p_j), so the supremum over 3 <= w1 < w2 <= 286 is the
# maximum over prime pairs p_i <= p_j of prod_{p_i<=p<=p_j}(1-2/p)^{-1} / (log p_j/log p_i)^2; for p_i = p_j = 3 this is 3.
# For w2 > 286, Rosser-Schoenfeld: for x >= 286, e^g log x (1-1/(2log^2x)) < prod_{p<=x}(1-1/p)^{-1} < e^g log x (1+1/(2log^2x)), and
# prod_{w1<=p<w2,p>=3}(1-2/p)^{-1} <= [prod_{w1<=p<w2}(1-1/p)^{-1}]^2 / C2.
# Run: python -I sieve_dimension.py > sieve_dimension.log
import math


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


P = primes_upto(300)
odd = [p for p in P if p >= 3]
C2 = 0.6601618158468696


def prod_range(a, b):
    r = 1.0
    for p in odd:
        if a <= p < b:
            r *= 1 / (1 - 2 / p)
    return r


best, arg = 0.0, None
cands = [p for p in odd if p <= 283]
for i, pi in enumerate(cands):
    for pj in cands[i:]:
        val = prod_range(pi, pj + 1e-9) / (math.log(pj + 1e-9) / math.log(pi)) ** 2
        if val > best:
            best, arg = val, (pi, "%d+" % pj)
for w1 in (2.0, 2.5):                 # w1 below 3 only makes the ratio smaller
    val = prod_range(w1, 3 + 1e-9) / (math.log(3 + 1e-9) / math.log(w1)) ** 2
    assert val < best
pts = sorted(set([2, 3] + [p for p in odd] + [p + 1 for p in odd] + [286]))
e = 1 / (2 * math.log(286) ** 2)
tailc = (1 / C2) * ((1 + e) / (1 - e)) ** 2
best_tail = 0.0
for w1 in pts:
    if w1 >= 286:
        continue
    val = prod_range(w1, 286) * tailc * (math.log(w1) / math.log(286)) ** 2
    best_tail = max(best_tail, val)
K = max(best, best_tail, tailc)
print("K: finite part %.4f at (w1,w2)=%s; tail part %.4f; w1>=286 part %.4f; K = %.4f" % (best, arg, best_tail, tailc, K))
assert abs(math.ceil(K * 1000) / 1000 - 3.0) < 1e-6, K
print("K used = 3, K^10 = %d" % 3 ** 10)
