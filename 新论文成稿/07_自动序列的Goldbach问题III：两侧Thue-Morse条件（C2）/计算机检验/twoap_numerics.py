# Numerical checks for two almost primes with Thue-Morse conditions.  python -I twoap_numerics.py > twoap_numerics.log
# (1) the density constant K of the dimension-2 sieve; (2) the parameters and the value of r; (3) the relative expansion bound of
# Lemma c6:lmm:rel against exact Fourier sums for small K; (4) the density X/(N/2) >= 1/10 for even N != 2^K; (5) a brute-force count.
import math, cmath, random, time, bisect
t0 = time.time()
random.seed(20261130)
def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]
# ---------------- (1) K ----------------
# K = sup over 2 <= w1 < w2 of prod_{w1<=p<w2, p odd} (1-2/p)^{-1} / (log w2/log w1)^2   (g(p) <= 2/p, sieving primes odd)
# Exact for w1 < w2 <= 286; for w2 > 286 use Rosser-Schoenfeld: for x >= 286, e^g log x (1-1/(2log^2x)) < prod_{p<=x}(1-1/p)^{-1} < e^g log x (1+1/(2log^2x)),
# and prod_{p>=3}(1-1/(p-1)^2)^{-1} = 1/C2: prod_{w1<=p<w2,p>=3}(1-2/p)^{-1} <= [prod_{w1<=p<w2}(1-1/p)^{-1}]^2 / C2.
P = primes_upto(300)
odd = [p for p in P if p >= 3]
C2 = 0.6601618158468696
def prod_range(a, b):
    r = 1.0
    for p in odd:
        if a <= p < b: r *= 1 / (1 - 2 / p)
    return r
best = 0.0; arg = None
# w1, w2 are real. For fixed primes in [w1, w2) the ratio is largest when w1 is the smallest such
# prime p_i itself (or w1 = 2, 3 below it) and w2 -> p_j^+ (just above the largest such prime p_j). So the supremum over real
# 3 <= w1 < w2 <= 286 is the maximum over prime pairs p_i <= p_j of prod_{p_i<=p<=p_j}(1-2/p)^{-1} / (log p_j/log p_i)^2,
# with w2 = p_j + 0. For p_i = p_j = 3 this is 3 (w1 = 3, w2 -> 3^+). v0.1 checked only integer w2 and found 1.954.
cands = [p for p in odd if p <= 283]
for i, pi in enumerate(cands):
    for pj in cands[i:]:
        val = prod_range(pi, pj + 1e-9) / (math.log(pj + 1e-9) / math.log(pi)) ** 2
        if val > best: best, arg = val, (pi, '%d+' % pj)
for w1 in (2.0, 2.5):                 # w1 below 3 only makes the ratio smaller
    val = prod_range(w1, 3 + 1e-9) / (math.log(3 + 1e-9) / math.log(w1)) ** 2
    assert val < best
pts = sorted(set([2, 3] + [p for p in odd] + [p + 1 for p in odd] + [286]))
# tail: w1 < 286 <= w2: bound prod(w1,286) * prod(286,w2); prod(286,w2) <= (1/C2) * ((1+e)/(1-e))^2 (log w2/log 286)^2 with e = 1/(2 log^2 286)
e = 1 / (2 * math.log(286) ** 2)
tailc = (1 / C2) * ((1 + e) / (1 - e)) ** 2
best_tail = 0.0
for w1 in pts:
    if w1 >= 286: continue
    val = prod_range(w1, 286) * tailc * (math.log(w1) / math.log(286)) ** 2
    best_tail = max(best_tail, val)
K = max(best, best_tail, tailc)
print('(1) K: finite part %.4f at (w1,w2)=%s; tail part %.4f; w1>=286 part %.4f; K = %.4f' % (best, arg, best_tail, tailc, K))
K = math.ceil(K * 1000) / 1000
assert abs(K - 3.0) < 1e-6, K
print('    K used = %.3f, K^10 = %.1f' % (K, K ** 10))
# ---------------- (2) parameters and r ----------------
kap = 2
def fund_err(s):            # IK Lemma 6.3: |V^{+-}/V - 1| <= e^{9k+1-s} K^10 for s >= 9k+1
    return math.exp(9 * kap + 1 - s) * K ** 10 if s >= 9 * kap + 1 else float('inf')
def Rbound(theta, E0, vp):
    # s0: e^{19-s0} K^10 = E0 ; u: u(1-1/vp) >= s0 and u >= s0 ; lambda > (1+E0)/(1-E0) * 2 * (ln(u/vp) - 1 + vp/u)
    s0 = 9 * kap + 1 + math.log(K ** 10 / E0)
    u = max(s0, s0 / (1 - 1 / vp))
    I = math.log(u / vp) - 1 + vp / u
    lam = (1 + E0) / (1 - E0) * kap * I
    return lam + vp / theta, (s0, u, lam)      # per factor: Omega(n) < lambda + log n/log y <= lambda + v'/theta
def best_r(theta):
    bestR = None
    for E0 in [0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2]:
        for k in range(1, 4000):
            vp = 1 + k * (theta / 200 if theta < 0.01 else 0.002)
            R, par = Rbound(theta, E0, vp)
            if bestR is None or R < bestR[0]: bestR = (R, E0, vp, par)
    R, E0, vp, (s0, u, lam) = bestR
    Rm = R * 1.0001 + 0.01          # margin for the o(1) terms
    r = math.ceil(Rm) - 1           # Omega(n) < R  =>  Omega(n) <= ceil(R) - 1, the same for N - n
    return r, 2 * r, R, E0, vp, s0, u, lam
for name, theta in [('every N, eta = 1.5e-4 (fl:thm:FL as stated)', 1.5e-4 - 1e-9),
                    ('every N, eta -> eta* = 5.684e-4 (fl:sec:eta)', 5.684e-4 - 1e-7),
                    ('good N, level 1-eps (tr:thm:T5x), eps = 0.01', 0.99)]:
    r, oF, R, E0, vp, s0, u, lam = best_r(theta)
    print('(2) %s: r = %d for each of n and N-n (so Omega(n(N-n)) <= %d); R = lambda + v/theta = %.3f with E0 = %.2f, v = %.6f, s0 = %.3f, u = %.1f, lambda = %.3f, v/theta = %.3f'
          % (name, r, oF, R, E0, vp, s0, u, lam, vp / theta))
# final parameters as stated in the module: lambda = lambda_min + 0.05, margin 0.05 for the o(1) terms
def final(theta, E0, vp, lam=None):
    s0 = 9 * kap + 1 + math.log(K ** 10 / E0)
    u = max(s0, s0 / (1 - 1 / vp))
    I = math.log(u / vp) - 1 + vp / u
    lam_min = (1 + E0) / (1 - E0) * kap * I
    if lam is None:
        lam = math.ceil((lam_min + 0.04) * 100) / 100     # v0.2: lambda rounded up to two decimals, margin >= 0.04
    assert lam > lam_min
    R = lam + vp / theta
    r = math.ceil(R + 0.02) - 1        # v0.2: margin 0.02 for the o(1) terms (they tend to 0)
    pos = (1 - E0) - (1 + E0) * kap * I / lam
    return s0, u, I, lam_min, lam, R, r, pos
# v0.2 (K = 3): the stated parameters of the module
for name, theta, E0, vp in [('eta = 1.5e-4', 1.5e-4, 0.01, 1.0003), ('eta* = 5.684e-4', 5.684e-4, 0.01, 1.0012), ('good N, theta = 0.99', 0.99, 0.01, 2.9)]:
    s0, u, I, lmin, lam, R, r, pos = final(theta, E0, vp)
    print('(2f) %s: E0 = %.3f, s0 = %.4f, v = %.5f, u = %.1f, I(u,v) = %.4f, lambda_min = %.4f, lambda = %.2f, positivity factor = %.5f, R = lambda + v/theta = %.3f, r = %d'
          % (name, E0, s0, vp, u, I, lmin, lam, pos, R, r))
# v0.2: the smallest eta for which the argument gives r = 1780 (optimised over v, E0 = 0.01, lambda = lambda_min + 0.04 rounded up, margin 0.02)
def r_of(theta):
    best = None
    for k in range(1, 4000):
        vp = 1 + k * theta / 200
        s0, u, I, lmin, lam, R, r, pos = final(theta, 0.01, vp, lam=None)
        if best is None or R < best[0]: best = (R, r, vp)
    return best
lo, hi = 5.5e-4, 5.684e-4
assert r_of(hi)[1] <= 1780 and r_of(lo)[1] > 1780
for _ in range(40):
    mid = (lo + hi) / 2
    if r_of(mid)[1] <= 1780: hi = mid
    else: lo = mid
print('(2g) r = 1780 needs eta > %.6e (bisection; at eta* = 5.684e-4: R = %.3f with v = %.6f)' % (hi, r_of(5.684e-4)[0], r_of(5.684e-4)[2]))
# ---------------- (3) the relative expansion bound ----------------
TT = [1 - 2 * (bin(n).count('1') & 1) for n in range(2 ** 17 + 1)]
def t(n): return TT[n]
Kd = 12
for trial in range(4):
    N = random.randrange(2 ** (Kd - 1), 2 ** Kd, 2)
    g = [t(n) * t(N - n) if n <= N else 0 for n in range(2 ** Kd)]
    def ghat(y, th):          # sum_{n<y} g(n) e(n th)
        return sum(g[n] * cmath.exp(2j * math.pi * n * th) for n in range(1, y))
    worst = 0.0
    for d in [3, 5, 7, 15, 21, 35, 105]:
        # S*(q) with sup over the initial intervals [0,y) used here (the bound needs only these)
        ys = [N // 3, N // 2, N]
        for y in ys:
            Sst = {}
            for q in set([q for q in range(2, 2 * d + 1) if d % q == 0 or (q % 2 == 0 and d % (q // 2) == 0)]):
                if q == 1: continue
                Sst[q] = sum(abs(ghat(y, a / q)) for a in range(q) if math.gcd(a, q) == 1)
            Rd = sum(Sst[q] + Sst[2 * q] for q in range(3, d + 1) if d % q == 0) / (2 * d)
            tot = sum(g[n] for n in range(1, y, 2))
            for c in random.sample(range(d), min(d, 4)):
                Dd = sum(g[n] for n in range(1, y, 2) if n % d == c) - tot / d
                worst = max(worst, abs(Dd) / Rd if Rd > 0 else 0)
    assert worst <= 1 + 1e-9, worst
    print('(3) N = %d: max |D(d,c,y)| / R_y(d) over d in {3,...,105}, three y, four classes = %.9f (must be <= 1)' % (N, worst))
# ---------------- (4) density ----------------
mins = {}
for K2 in range(6, 14):
    for N in range(2 ** (K2 - 1), 2 ** K2, 2):
        if N & (N - 1) == 0: continue
        mN = sum(TT[n] * TT[N - n] for n in range(1, N, 2)) / (N // 2)
        dens = 0.25 * (1 - abs(mN))      # lower bound for X/(N/2) without the one-sided sums
        if K2 not in mins or abs(mN) > mins[K2][0]: mins[K2] = (abs(mN), N)
    print('(4) K = %2d: max |m_N| over even N in [2^%d, 2^%d), N != 2^K: %.4f at N = %d' % (K2, K2 - 1, K2, mins[K2][0], mins[K2][1]))
# exact X/(N/2) for all four sign pairs, N in [2^13, 2^14)
mind = 1.0; argd = None
for N in range(2 ** 11, 2 ** 12, 2):
    if N & (N - 1) == 0: continue
    for e1 in (1, -1):
        for e2 in (1, -1):
            X = sum(1 for n in range(1, N, 2) if TT[n] == e1 and TT[N - n] == e2)
            if X / (N / 2) < mind: mind, argd = X / (N / 2), (N, e1, e2)
print('(4) min over even N in [2^11,2^12), N != 2^K, and sign pairs of X/(N/2) = %.4f at %s (theorem: >= 1/10 - o(1))' % (mind, argd))
# ---------------- (5) brute force: n, N-n odd, both with at most two prime factors ----------------
B = 2 ** 17
Om = [0] * (B + 1)
for p in primes_upto(B):
    pk = p
    while pk <= B:
        for m in range(pk, B + 1, pk): Om[m] += 1
        pk *= p
good2 = [n for n in range(3, B, 2) if Om[n] <= 2]
worst = {}
for N in range(2 ** 12, B, 2):
    sub = [n for n in good2[:bisect.bisect_left(good2, N - 2)] if Om[N - n] <= 2]
    for e1 in (1, -1):
        for e2 in (1, -1):
            if N & (N - 1) == 0 and e1 * e2 == (-1) ** (N.bit_length() - 1): continue
            c = sum(1 for n in sub if TT[n] == e1 and TT[N - n] == e2)
            v = c * math.log(N) ** 2 / N
            if (e1, e2) not in worst or v < worst[(e1, e2)][0]: worst[(e1, e2)] = (v, N)
    if N == 2 ** 13: break
for k, v in sorted(worst.items()):
    print('(5) N in [2^12, 2^13], signs %s: min count(Omega(n),Omega(N-n) <= 2) * log^2 N / N = %.3f at N = %d' % (k, v[0], v[1]))
print('elapsed %.0f s' % (time.time() - t0))
