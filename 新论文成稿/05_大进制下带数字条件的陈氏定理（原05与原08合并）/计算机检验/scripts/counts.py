# X1 task 39: exact counts for N <= 10^6 (integer arithmetic only: sieve, digit sums, NTT convolution mod 998244353).
#   R(N; a, a2) = #{p < N prime: s_b(p) = a, s_b(N-p) = a2 (mod m)}
#   D(N; a, a2) = #{1 <= n < N: (n, b) = 1, s_b(n) = a, s_b(N-n) = a2 (mod m)}     (the digital model, = automaton count)
# The prediction for R is D * pi(N) / C(N), C(N) = #{1 <= n < N: (n, b) = 1}.  Ratios are printed as integers x 1000.
import sys, os, random
from math import gcd
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE) if False else None
import importlib.util
def _load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + '.py'))
    mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod); return mod
ntt = _load('ntt'); aut = _load('automaton')

NMAX = 10 ** 6
NFFT = 1 << 21
out_lines = []
def say(s=''):
    print(s); out_lines.append(s)

def sieve(n):
    s = np.ones(n, dtype=bool); s[:2] = False
    for p in range(2, int(n ** 0.5) + 1):
        if s[p]: s[p * p::p] = False
    return s

def digit_sums(n, b):
    x = np.arange(n, dtype=np.int64); s = np.zeros(n, dtype=np.int64)
    while x.any():
        s += x % b; x //= b
    return s

isp = sieve(NMAX)
pi_cum = np.cumsum(isp.astype(np.int64))           # pi_cum[x] = #{p <= x}

def run(b, m):
    g = gcd(m, b - 1)
    say('=' * 100)
    say('b = %d, m = %d, g = gcd(m, b-1) = %d; N < %d' % (b, m, g, NMAX))
    s = digit_sums(NMAX, b)
    cop = np.array([gcd(int(x), b) == 1 for x in range(b)])[np.arange(NMAX) % b]
    cop[0] = False
    C_cum = np.cumsum(cop.astype(np.int64))
    A = [(isp & (s % m == a)).astype(np.int64) for a in range(m)]
    P = [(cop & (s % m == a)).astype(np.int64) for a in range(m)]
    B = []
    for a in range(m):
        x = (s % m == a).astype(np.int64); x[0] = 0; B.append(x)
    pairs = [(i, j) for i in range(m) for j in range(m)]
    R = ntt.convolve_many(A, B, pairs, NFFT)
    D = ntt.convolve_many(P, B, pairs, NFFT)
    R = {k: v[:NMAX] for k, v in R.items()}; D = {k: v[:NMAX] for k, v in D.items()}
    # 1. the automaton gives the same D (random and special N)
    random.seed(b * 100 + m)
    sample = [random.randrange(10, NMAX) for _ in range(300)]
    special = []
    K = 1
    while b ** (K + 1) < NMAX:
        K += 1
    for KK in range(3, K + 1):
        for c in range(1, b):
            for N in (c * b ** KK, (c + 1) * b ** KK - 1, c * b ** KK + 1, (c + 1) * b ** KK - 2):
                if N < NMAX: special.append(N)
    bad = 0
    for N in sample + special:
        c = aut.counts(N, b, m, 'p')
        for (i, j) in pairs:
            if c[i][j] != int(D[(i, j)][N]): bad += 1
    say('automaton = convolution for %d values of N (300 random, %d special): mismatches %d' % (len(sample) + len(special), len(special), bad))
    # 2. per even N in [N1, NMAX): admissible pairs, zeros, ratios
    N1 = 10 ** 5
    Ns = np.arange(N1, NMAX, 2)
    piN = pi_cum[Ns - 1]; CN = C_cum[Ns - 1]
    adm_any_zeroR = np.zeros(len(Ns), dtype=bool); adm_any_zeroD = np.zeros(len(Ns), dtype=bool)
    ratios = []
    small_p_b = sum(1 for p in range(2, b + 1) if isp[p] and b % p == 0)
    viol = 0
    mind_num = None
    for (a, a2) in pairs:
        admissible = ((Ns - a - a2) % g == 0) & (gcd(a, g) == 1)
        r = R[(a, a2)][Ns]; d = D[(a, a2)][Ns]
        z_d = admissible & (d == 0); z_r = admissible & (r == 0)
        adm_any_zeroR |= z_r; adm_any_zeroD |= z_d
        viol += int(np.sum(admissible & (d == 0) & (r > small_p_b)))
        sel = admissible & (d > 0)
        rat = (r[sel].astype(np.int64) * CN[sel] * 1000) // (d[sel].astype(np.int64) * piN[sel])
        ratios.append(rat)
        dens = (d[sel].astype(np.int64) * 10 ** 6) // CN[sel]       # normalised density x 10^6
        if dens.size:
            k = int(np.argmin(dens)); val = int(dens[k])
            if mind_num is None or val < mind_num[0]:
                mind_num = (val, int(Ns[sel][k]), (a, a2))
    rat = np.concatenate(ratios)
    say('even N in [%d, %d): %d values; admissible pairs: a + a2 = N (mod g), gcd(a, g) = 1' % (N1, NMAX, len(Ns)))
    say('  N with an admissible pair of zero model count D: %d;  N with an admissible pair of zero prime count R: %d' % (
        int(adm_any_zeroD.sum()), int(adm_any_zeroR.sum())))
    say('  admissible pairs with D = 0 but R > #{p | b} (would contradict the criterion): %d' % viol)
    zr_not_zd = adm_any_zeroR & ~adm_any_zeroD
    say('  N with R = 0 for some admissible pair although D > 0 for all: %d' % int(zr_not_zd.sum()))
    q = np.percentile(rat, [0, 1, 50, 99, 100]).astype(np.int64)
    say('  R / (D pi(N)/C(N)) x 1000 over admissible pairs with D > 0: min %d, 1%% %d, median %d, 99%% %d, max %d' % tuple(q))
    say('  smallest normalised model density D/C(N) x 10^6 among admissible pairs with D > 0: %d at N = %d, (a, a2) = %s' % mind_num)
    zlist = [int(x) for x in Ns[adm_any_zeroD]]
    open(os.path.join(HERE, '..', 'zeroD_b%d_m%d.txt' % (b, m)), 'w').write(' '.join(str(x) for x in zlist) + chr(10))
    say('  the N with a zero model count (first 40): %s' % zlist[:40])
    # 3. the rigid families
    say('  rigid families c b^K, (c+1) b^K - 1 and the neighbours c b^K + 1, (c+1) b^K - 2 (K >= 3, N even, N < 10^6):')
    for N in sorted(set(special)):
        if N % 2 or N < 3: continue
        zs = [(a, a2) for (a, a2) in pairs if (N - a - a2) % g == 0 and gcd(a, g) == 1 and D[(a, a2)][N] == 0]
        nzR = [(a, a2) for (a, a2) in zs if R[(a, a2)][N] > small_p_b]
        kap = sorted(aut.kappa_counts(N, b, 'p'))
        say('    N = %8d = %s (base %d): admissible pairs with D = 0: %d of %d; of these with R > #{p|b}: %d; kappa values (exact): %s' % (
            N, ''.join(str(x) for x in reversed(aut.digits(N, b))), b, len(zs),
            sum(1 for (a, a2) in pairs if (N - a - a2) % g == 0 and gcd(a, g) == 1), len(nzR), kap))

for (b, m) in ((5, 3), (7, 4), (7, 5)):
    run(b, m)
open(os.path.join(HERE, '..', 'numerics_counts.txt'), 'w', encoding='utf-8', newline='\n').write('\n'.join(out_lines) + '\n')
