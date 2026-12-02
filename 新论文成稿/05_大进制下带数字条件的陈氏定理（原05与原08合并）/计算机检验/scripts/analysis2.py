# X1 task 39: (a) the zero model counts for b = 7, m = 5 are kappa-range effects; (b) dichotomy for large K by the automaton;
# (c) the missing-digit version (prime counts for N <= 10^6 by NTT; automaton for large K).  Integer arithmetic only.
import os, random
from math import gcd
import numpy as np
import importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod); return mod
ntt = _load('ntt'); aut = _load('automaton')
lines = []
def say(s=''):
    print(s); lines.append(s)

# ---------------------------------------------------------------- (a)
say('(a) b = 7, m = 5: the even N in [10^5, 10^6) with an admissible pair of zero model count')
zl = [int(x) for x in open(os.path.join(HERE, '..', 'zeroD_b7_m5.txt')).read().split()]
sizes = {}
for N in zl:
    k = len(aut.kappa_counts(N, 7, 'p'))
    sizes[k] = sizes.get(k, 0) + 1
say('  %d values of N; number of distinct kappa values (exact): %s' % (len(zl), dict(sorted(sizes.items()))))
random.seed(11)
zs = set(zl); ok = 0; tot = 0; lowk = 0
for _ in range(3000):
    N = 2 * random.randrange(50000, 500000)
    if N in zs: continue
    tot += 1
    k = len(aut.kappa_counts(N, 7, 'p'))
    if k >= 5: ok += 1
    else: lowk += 1
say('  control: %d random even N without a zero model count: %d have >= 5 kappa values, %d have fewer' % (tot, ok, lowk))
say('  so at this size (6-7 digits) the extra zeros are N whose borrow count takes fewer than m = 5 values.')
say('')

# ---------------------------------------------------------------- (b)
def min_density(N, b, m, rule):
    g = gcd(m, b - 1)
    c = aut.counts(N, b, m, rule)
    tot = sum(sum(r) for r in c)
    adm = [(a, a2) for a in range(m) for a2 in range(m) if (N - a - a2) % g == 0 and gcd(a, g) == 1]
    # normalised so that an equidistributed pair has value 1: share of the pair among the admissible ones
    vals = []
    zeros = 0
    emax = 0
    for (a, a2) in adm:
        cnt = c[a][a2]
        if cnt == 0:
            zeros += 1; continue
        vals.append((cnt * len(adm) * 10 ** 6) // tot)      # x 10^6
        # exponent e with b^e <= (average)/(count) < b^(e+1), in integers
        e = 0
        while cnt * len(adm) * b ** (e + 1) <= tot:
            e += 1
        emax = max(emax, e)
    return (min(vals) if vals else 0), (max(vals) if vals else 0), len(adm), zeros, emax

say('(b) the automaton for large K. For each N: admissible pairs with count exactly 0; and over the others the min and max of')
say('    (count of the pair)/(average over admissible pairs) x 10^6, and e = max floor(log_b(average/count)) (the smallest density is b^-e)')
random.seed(7)
for (b, m) in ((5, 3), (7, 5), (11, 4), (31, 7)):
    K = 40
    fams = []
    for _ in range(3):
        fams.append(('random', random.randrange(b ** (K - 1), b ** K) // 2 * 2))
    c = 3 if b > 3 else 1
    fams.append(('c b^K', c * b ** K))
    fams.append(('(c+1) b^K - 1', (c + 1) * b ** K - 1 if ((c + 1) * b ** K - 1) % 2 == 0 else (c + 2) * b ** K - 1))
    fams.append(('c b^K + 1', c * b ** K + 1 if (c * b ** K + 1) % 2 == 0 else c * b ** K + 2))
    for T in (1, 2, 3, 5, 8):
        top = random.randrange(b ** (T - 1), b ** T)
        N = top * b ** (K - T)                       # forced zero run up to K - T, T free top digits
        fams.append(('top %d digits, zeros below' % T, N if N % 2 == 0 else N + b ** (K - T)))
    N = c * b ** K + 2 * b ** 20
    fams.append(('c b^K + 2 b^20 (one middle digit)', N if N % 2 == 0 else N + 1 * 0 + b ** 20 * 2))
    d01 = sum(random.choice((0, b - 1)) * b ** i for i in range(1, K)) + 1 * b ** K
    fams.append(('digits in {0, b-1} at random', d01 if d01 % 2 == 0 else d01 + 1))
    say('  b = %d, m = %d, K = %d' % (b, m, K))
    for (name, N) in fams:
        for rule in ('p', 'pp'):
            lo, hi, na, z, e = min_density(N, b, m, rule)
            say('    %-36s rule %-2s: exact zeros %2d of %2d; nonzero: min %8d  max %8d  e = %d' % (name, rule, z, na, lo, hi, e))
say('')

# ---------------------------------------------------------------- (c)
say('(c) the missing-digit version: p and N - p both without the digit a0 (base b)')
NMAX = 10 ** 6; NFFT = 1 << 21
s = np.ones(NMAX, dtype=bool); s[:2] = False
for p in range(2, 1001):
    if s[p]: s[p * p::p] = False
for (b, a0) in ((5, 2), (5, 4), (7, 3), (7, 6)):
    x = np.arange(NMAX, dtype=np.int64); ok = np.ones(NMAX, dtype=bool)
    while x.any():
        ok &= ~((x % b == a0) & (x > 0)); x //= b
    A = (s & ok).astype(np.int64); B = ok.astype(np.int64); B[0] = 0
    R = ntt.convolve_many([A], [B], [(0, 0)], NFFT)[(0, 0)][:NMAX]
    Ns = np.arange(10 ** 4, NMAX, 2)
    r = R[Ns]
    zero = Ns[r == 0]
    say('  b = %d, a0 = %d: even N in [10^4, 10^6): min count %d; N with count 0: %d %s' % (b, a0, int(r.min()), len(zero),
        [int(v) for v in zero[:10]]))
    # automaton (model: n coprime to b, both sides avoid a0, N - n also coprime to b) for large K
    random.seed(b * 10 + a0)
    worst = None
    for trial in range(60):
        K = 30
        if trial < 20:
            N = random.randrange(b ** (K - 1), b ** K)
        elif trial < 40:
            N = sum(random.choice((0, 1, b - 2, b - 1, a0)) * b ** i for i in range(K)) + b ** K
        else:
            N = random.randrange(1, b) * b ** K + random.randrange(0, b ** 3)
        if N % 2: N += 1
        c = aut.counts(N, b, 1, 'pp', missing=a0)[0][0]
        # compare with the product density ((b-1)/b)^(2K') N, K' = number of digits of N
        Kp = len(aut.digits(N, b))
        ratio = (c * b ** (2 * Kp) * 10 ** 6) // ((b - 1) ** (2 * Kp) * N)
        if worst is None or ratio < worst[0]: worst = (ratio, N, Kp)
    say('    automaton, 60 large N (random, digits in {0,1,b-2,b-1,a0}, near c b^K): min of count/(((b-1)/b)^(2K) N) x 10^6 = %d (K = %d); '
        'lower bound ((b-2)b/(b-1)^2)^K x 10^6 = %d' % (worst[0], worst[2], ((b - 2) * b) ** worst[2] * 10 ** 6 // (b - 1) ** (2 * worst[2])))
open(os.path.join(HERE, '..', 'numerics_analysis.txt'), 'w', encoding='utf-8', newline='\n').write('\n'.join(lines) + '\n')
