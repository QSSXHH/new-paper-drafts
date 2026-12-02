# X1 task 41: numerics for missingdigit_2sided.tex (integer arithmetic only).
#  (A) the last-digit condition nu*_N(b) >= 1: all bases 3..60, all N0 (N even), all a0;
#  (B) b = 5, 7, every a0 != 0, even N in [10^4, 10^6): prime representations p + m, p, m both without the digit a0,
#      p > b prime, gcd(m, b) = 1; zero counts; model count Z_N (integers); the top-imbalance length L_top(N);
#  (C) the completion counts h_i(beta) for K = 40: comparability |h_i(0)/h_i(1) - 1| <= 9/(b-2) below the top region.
import os, random
from math import gcd
import numpy as np
import importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('ntt', os.path.join(HERE, 'ntt.py'))
ntt = importlib.util.module_from_spec(spec); spec.loader.exec_module(ntt)
lines = []
def say(s=''):
    print(s); lines.append(s)

def digits(N, b):
    d = []
    while N:
        d.append(N % b); N //= b
    return d

def nustar(N0, b, a0):
    return [r for r in range(b) if gcd(r, b) == 1 and gcd((N0 - r) % b, b) == 1 and r != a0 and (N0 - r) % b != a0]

# (A)
say('(A) nu*_N(b) = #{r: (r(N0-r),b)=1, r != a0, N0-r != a0 mod b}; cases (N0, a0) with nu* = 0 (N0 even if b even)')
last_bad = 0
for b in range(3, 61):
    bad = []
    for N0 in range(b):
        if b % 2 == 0 and N0 % 2: continue
        for a0 in range(b):
            if not nustar(N0, b, a0): bad.append((N0, a0))
    if bad:
        last_bad = b
        say('  b=%2d: %d cases, e.g. %s' % (b, len(bad), bad[:8]))
say('  largest b <= 60 with a failure: %d' % last_bad)

def count_matrix(Ni, b, a0):
    A = [[0, 0], [0, 0]]
    for beta in (0, 1):
        for d in range(b):
            if d == a0: continue
            bp = 1 if d + beta > Ni else 0
            e = Ni - d - beta + b * bp
            if e == a0: continue
            A[beta][bp] += 1
    return A

def hvec(N, b, a0):
    """h[i] = (h_i(0), h_i(1)) for i = 1..K, h_K = (1, 0); exact integers."""
    Nd = digits(N, b); K = len(Nd)
    h = {K: (1, 0)}
    for i in range(K - 1, 0, -1):
        A = count_matrix(Nd[i], b, a0)
        h[i] = (A[0][0] * h[i + 1][0] + A[0][1] * h[i + 1][1], A[1][0] * h[i + 1][0] + A[1][1] * h[i + 1][1])
    return h, Nd, K

def L_top(N, b, a0):
    h, Nd, K = hvec(N, b, a0)
    for i in range(K - 1, 0, -1):
        x, y = h[i]
        if x > 0 and y > 0 and 2 * x >= y and 2 * y >= x:
            return K - 1 - i, h, Nd, K
    return K - 1, h, Nd, K

def Zmodel(N, b, a0):
    h, Nd, K = hvec(N, b, a0)
    Z = 0
    for r in nustar(Nd[0], b, a0):
        Z += h[1][1 if r > Nd[0] else 0]
    return Z

# (B)
LIM = 10 ** 6
sieve = np.ones(LIM, dtype=bool); sieve[:2] = False
for i in range(2, int(LIM ** 0.5) + 1):
    if sieve[i]: sieve[i * i::i] = False
NFFT = 1 << 21
say('(B) even N in [10^4, 10^6): R(N) = #{p > b prime: p, N-p without digit a0, gcd(N-p, b) = 1}, Z(N) = same with integers')
for b in (5, 7):
    n = np.arange(LIM, dtype=np.int64)
    cop = np.array([gcd(int(x), b) == 1 for x in range(b)])[n % b]
    for a0 in range(1, b):
        D = np.ones(LIM, dtype=bool); x = n.copy()
        while True:
            nz = x > 0
            if not nz.any(): break
            D &= ~(nz & (x % b == a0)); x //= b
        P = (sieve & D & (n > b)).astype(np.int64)
        Qm = (D & cop).astype(np.int64)
        out = ntt.convolve_many([P, Qm], [Qm], [(0, 0), (1, 0)], NFFT)
        Rc = out[(0, 0)][:LIM]; Zc = out[(1, 0)][:LIM]
        Ns = np.arange(10 ** 4, LIM, 2)
        zeroN = [int(N) for N in Ns if Rc[N] == 0]
        # check the model count against the automaton on a sample
        for N in random.Random(a0 * 100 + b).sample(list(Ns), 20) + zeroN[:20]:
            assert Zmodel(int(N), b, a0) == int(Zc[N]), (b, a0, N)
        info = []
        for N in zeroN[:12]:
            Lt, h, Nd, K = L_top(N, b, a0)
            info.append('%d[%s] nu*=%d Z=%d Ltop=%d' % (N, ''.join(str(d) for d in reversed(Nd)), len(nustar(Nd[0], b, a0)), int(Zc[N]), Lt))
        minR = int(min(Rc[N] for N in Ns if Rc[N] > 0))
        say('  b=%d a0=%d: #N with R(N)=0: %d; min positive R: %d; first zero N (base-b digits, nu*, Z, L_top): %s'
            % (b, a0, len(zeroN), minR, '; '.join(info) if info else '-'))
        # L_top distribution and its relation with zeros
        sample = random.Random(7 * a0 + b).sample(list(Ns), 4000)
        big = sum(1 for N in sample if L_top(int(N), b, a0)[0] >= 3)
        zl = [L_top(N, b, a0)[0] for N in zeroN]
        say('      L_top >= 3 in %d of 4000 random even N; L_top of the zero N: min %s, max %s'
            % (big, min(zl) if zl else '-', max(zl) if zl else '-'))

# (C) comparability for K = 40
say('(C) K = 40: max over the balanced region of (b-2)|h_i(0)/h_i(1) - 1| (Lemma 3.2 asserts <= 9), and L_top')
for b in (11, 31, 101):
    rng = random.Random(b)
    worst = 0; Lmax = 0; cnt = 0
    for trial in range(300):
        a0 = rng.randrange(1, b)
        K = 40
        mode = trial % 3
        if mode == 0:
            N = rng.randrange(b ** (K - 1), b ** K)
        elif mode == 1:
            N = sum(rng.choice((0, 1, 2, b - 3, b - 2, b - 1, a0)) * b ** i for i in range(K - 1)) + rng.randrange(1, b) * b ** (K - 1)
        else:
            N = sum(rng.choice((0, b - 1, a0, 2 * a0 % b)) * b ** i for i in range(K - 1)) + rng.randrange(1, b) * b ** (K - 1)
        Lt, h, Nd, KK = L_top(N, b, a0)
        Lmax = max(Lmax, Lt)
        for i in range(KK - 2 - Lt, 0, -1):   # strictly below the topmost balanced position
            x, y = h[i]
            assert x > 0 and y > 0
            # (b-2)|x/y - 1| as an integer floor
            v = ((b - 2) * abs(x - y)) // min(x, y)
            worst = max(worst, v); cnt += 1
    say('  b=%3d: 300 N, %d positions checked: max floor((b-2)|rho-1|) (with min in the denominator) = %d; max L_top = %d' % (b, cnt, worst, Lmax))
# (D) the top position: h_{K-1}(beta) = #{x in [0, t-beta]: x != a0, t-beta-x != a0}; balanced iff both > 0, ratio in [1/2, 2]
say('(D) top digit t, h_{K-1} = (h(0), h(1)): unbalanced (t, a0) pairs for 3 <= b <= 300, a0 >= 1')
bad2 = 0; bad1 = set()
for b in range(3, 301):
    for a0 in range(1, b):
        for t in range(1, b):
            x = sum(1 for d in range(t + 1) if d != a0 and t - d != a0)
            y = sum(1 for d in range(t) if d != a0 and t - 1 - d != a0)
            if not (x > 0 and y > 0 and 2 * x >= y and 2 * y >= x):
                if a0 >= 2: bad2 += 1
                else: bad1.add(t)
say('  a0 >= 2: %d unbalanced cases (so L_top(N) = 0 for every N); a0 = 1: unbalanced exactly for top digits t in %s' % (bad2, sorted(bad1)))
open(os.path.join(HERE, '..', 'numerics_missingdigit.txt'), 'w', encoding='utf-8', newline='\n').write('\n'.join(lines) + '\n')
