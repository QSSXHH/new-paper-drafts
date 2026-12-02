# X1 task 40: primes against the digital model, by borrow class (the class-(B) main term), integer arithmetic only.
# For even N < 2*10^6 and (b, m): for each (a mod g, kappa0 mod M) compare
#   A = #{p < N prime, (N-p, b) = 1, p = a (g), kappa_N(p) = kappa0 (M)}
# with the cell model  P = sum_C pi_C(a) * D_C(a, kappa0) / T_C(a),  where C runs over the cells "length and two leading digits of n",
#   pi_C(a) = #{p in C prime, p < N, (N-p, b) = 1, p = a (g)},  D_C, T_C the same counts over all integers n in C with
#   (n(N-n), b) = 1 (the integer model; kappa0 condition for D_C).
# cells: two leading significant digits and the length of n.  Theorem 5.1 of majorarc_B.tex predicts A/P -> 1 (with the class-(B) term included), also when the borrow classes are far
# from uniform.  We print A, P (rounded down), 1000*A/P, and 1000*(model share of the class) * M (1000 = uniform).
import os, random
from math import gcd
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LIM = 2 * 10 ** 6
sieve = np.ones(LIM, dtype=bool); sieve[:2] = False
for i in range(2, int(LIM ** 0.5) + 1):
    if sieve[i]:
        sieve[i * i::i] = False
lines = []
def say(s=''):
    print(s); lines.append(s)

def digits(N, b):
    d = []
    while N:
        d.append(N % b); N //= b
    return d

def analyse(N, b, m, label):
    g = gcd(m, b - 1); M = m // g
    Nd = digits(N, b); K = len(Nd)
    n = np.arange(N, dtype=np.int64)
    beta = np.zeros(N, dtype=np.int64); kap = np.zeros(N, dtype=np.int64)
    p = np.ones(N, dtype=np.int64)
    for i in range(K):
        d = (n // p) % b
        beta = ((d + beta) > Nd[i]).astype(np.int64)
        kap += beta
        p *= b
    assert int(beta[1:].max()) == 0          # n <= N - 1 never borrows out of the top
    adm = np.array([gcd(int(x), b) == 1 for x in range(b)])
    admpp = adm[n % b] & adm[(N - n) % b]
    admpp[0] = False
    # cells: the two leading significant digits of n together with its length (n in [u b^j, (u+1) b^j), b <= u < b^2),
    # so that the prime density varies by a factor 1 + O(1/(b log n)) inside a cell, also for small n
    L = np.ones(N, dtype=np.int64); pw = b
    while pw <= N:
        L += (n >= pw).astype(np.int64); pw *= b
    j = np.maximum(L - 2, 0)
    u = n // (np.int64(b) ** j)
    cell = j * (b * b) + u
    ncell = int(cell.max()) + 1
    cls = (n % g) * M + (kap % M)
    idx = cell * (g * M) + cls
    Dall = np.bincount(idx[admpp], minlength=ncell * g * M).reshape(ncell, g, M)
    pr = admpp & sieve[:N]
    Apr = np.bincount(idx[pr], minlength=ncell * g * M).reshape(ncell, g, M)
    out = []
    for a in range(g):
        if gcd(a, g) != 1: continue
        Tc = Dall[:, a, :].sum(axis=1)          # T_C(a)
        pic = Apr[:, a, :].sum(axis=1)          # pi_C(a)
        for k0 in range(M):
            A = int(Apr[:, a, k0].sum())
            # P = sum_C pic * D_C / T_C  as an exact fraction: compute floor(1000 * A / P) via integers
            # P * L = sum_C pic * D_C * (L / T_C) with L = lcm is too big; use rational with common denominator by Python ints
            num = 0; den = 1
            from fractions import Fraction
            P = Fraction(0)
            for c in range(ncell):
                if Tc[c] > 0 and pic[c] > 0:
                    P += Fraction(int(pic[c]) * int(Dall[c, a, k0]), int(Tc[c]))
            share = Fraction(int(Dall[:, a, k0].sum()), int(Tc.sum()))
            ratio = (1000 * A * P.denominator) // P.numerator if P > 0 else None
            out.append((a, k0, A, int(P), ratio, int(1000 * share * M)))
    return out, g, M

random.seed(4040)
worst = {}
for (b, m) in ((5, 3), (7, 4), (7, 5), (11, 4)):
    g = gcd(m, b - 1); M = m // g
    Ns = []
    for _ in range(3):
        N = random.randrange(10 ** 6, LIM); Ns.append(('random', N - N % 2))
    K = len(digits(10 ** 6, b))
    # near-rigid and structured N of the same size
    for u in range(1, b):
        x = u * b ** (K - 1) + 1
        if x < LIM: Ns.append(('u b^L + 1 (u=%d)' % u, x if x % 2 == 0 else x + 1)); break
    for T in (2, 3, 4):
        x = random.randrange(b ** (T - 1), b ** T) * b ** (K - T)
        while x >= LIM or x < 10 ** 5: x = random.randrange(b ** (T - 1), b ** T) * b ** (K - T)
        Ns.append(('top %d digits, zeros below' % T, x if x % 2 == 0 else x + b ** (K - T) * 0 + 0))
        y = (random.randrange(b ** (T - 1), b ** T) + 1) * b ** (K - T) - 1
        while y >= LIM or y < 10 ** 5: y = (random.randrange(b ** (T - 1), b ** T) + 1) * b ** (K - T) - 1
        Ns.append(('top %d digits, b-1 below' % T, y))
    x = 2 * b ** (K - 1) + 2 * b ** (K // 2)
    if x < LIM: Ns.append(('2 b^L + 2 b^(K/2)', x if x % 2 == 0 else x + 1))
    say('b = %d, m = %d (g = %d, M = %d); columns: a, kappa0, actual A, cell model P, 1000 A/P, 1000 M x (model share)' % (b, m, g, M))
    for name, N in Ns:
        if N % 2: N += 0
        res, g_, M_ = analyse(N, b, m, name)
        s = '  N = %7d %-28s' % (N, name)
        for (a, k0, A, P, ratio, sh) in res:
            s += ' | (%d,%d) %6d %6d %4s %4d' % (a, k0, A, P, ratio if ratio is not None else '-', sh)
            if A >= 200 and ratio is not None:
                key = (b, m)
                dev = abs(ratio - 1000)
                if key not in worst or dev > worst[key][0]:
                    worst[key] = (dev, N, a, k0, A, ratio, sh)
        say(s)
say('largest |1000 A/P - 1000| over classes with A >= 200:')
for key, v in sorted(worst.items()):
    say('  (b,m) = %s: %d  (N = %d, class (%d,%d), A = %d, 1000A/P = %d, 1000 M share = %d)' % ((key,) + v))
open(os.path.join(HERE, '..', 'numerics_primes.txt'), 'w', encoding='utf-8', newline='\n').write('\n'.join(lines) + '\n')
