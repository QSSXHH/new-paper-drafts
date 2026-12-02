# V12 task 9/10: exact checks (stdlib only, python -I).
# (1) Lambda_r and the thresholds 2/Lambda_r, 1/Lambda_r.
# (2) Split across a quiet block (V12 notes sec. 3 = V10 quietblock Lemma 2.1): if N is constant on digit positions [E,P) and
#     v avoids the cylinder {digits [E,E+r) of v all equal to that digit}, then chi_N(n) = H_{beta}(u) * L_beta(v) with
#     L_beta(v) depending only on v mod 2^(E+r).  Checked for random N, E, P, r and all odd n < N.
import math, random

def t(n):
    return -1 if bin(n).count('1') % 2 else 1

def Lam(r):
    return r + 1 - math.log(4 / (1 + 3.0 ** (-r))) / math.log(3)

print('r  Lambda_r   1/Lambda_r  2/Lambda_r')
for r in range(3, 12):
    print('%2d %9.5f %10.5f %10.5f' % (r, Lam(r), 1 / Lam(r), 2 / Lam(r)))

random.seed(20261130)
bad = 0; cases = 0; checked = 0
for trial in range(300):
    K = random.randint(10, 16)
    E = random.randint(0, K - 5)
    P = random.randint(E + 3, K - 1)
    d = random.randint(0, 1)
    N = random.getrandbits(K) | (1 << (K - 1))
    for i in range(E, P):
        N = (N | (1 << i)) if d else (N & ~(1 << i))
    N &= ~1  # even
    if N < (1 << (K - 1)): continue
    # recheck constancy after forcing evenness
    if any(((N >> i) & 1) != d for i in range(E, P)): continue
    r = random.randint(1, P - E)
    U, V = N >> P, N & ((1 << P) - 1)
    table = {}
    cases += 1
    for n in range(1, N, 2):
        u, v = n >> P, n & ((1 << P) - 1)
        beta = 1 if v > V else 0
        # identity chi_N(n) = H_beta(u) * Lambda(v)
        H = t(u) * t(U - u - beta)
        Lv = t(v) * t((V - v) % (1 << P))
        if t(n) * t(N - n) != H * Lv:
            bad += 1
        # cylinder check
        blk = (v >> E) & ((1 << r) - 1)
        if blk == (((1 << r) - 1) if d else 0):
            continue
        key = v & ((1 << (E + r)) - 1)
        val = (beta, Lv)
        if key in table and table[key] != val:
            bad += 1
        table[key] = val
        checked += 1
print('split cases %d, odd n checked off the cylinder %d, mismatches %d' % (cases, checked, bad))
