# v9_ea_check.py -- V9 task 49: independent numerical check of Theorem E_aut (theoremE_all v0.1, Sec 6) at d = 1 and d = 101.
# Own code (not V7's script).  int64 for all integer arithmetic; float64 only for the weights 1/log m.  Run with python -I.
import numpy as np, math, sys

X = 20_000_000
HS = [0, 10**6 + 2, 3**15 + 1, 10**6 + 3]
DS = [1, 101]
q, M = 3, 4

def primes_below(n):
    s = np.ones(n, dtype=np.bool_)
    s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0].astype(np.int64)

def s3_upto(n):
    s = np.zeros(n, dtype=np.int64)
    for k in range(1, n):          # vectorised by blocks below
        break
    # digit sum by repeated division, vectorised
    v = np.arange(n, dtype=np.int64)
    while True:
        nz = v > 0
        if not nz.any():
            break
        s += v % 3
        v //= 3
    return s

def leading_digit_is_1(n_arr):
    v = n_arr.copy()
    out = np.zeros_like(v)
    # leading ternary digit: divide by 3 until < 3
    while True:
        big = v >= 3
        if not big.any():
            break
        v[big] //= 3
    return (v == 1)

top = X + max(HS) + 2
s3 = s3_upto(top)
n_all = np.arange(top, dtype=np.int64)
a_str = (leading_digit_is_1(n_all) & (n_all % 4 == 1)).astype(np.float64)
a_uni = np.cos(2 * math.pi * (s3 % 8).astype(np.float64) / 8.0)
a_full = a_str + a_uni
P = primes_below(X)
piX = len(P)
m = np.arange(2, X, dtype=np.int64)
logm = np.log(m.astype(np.float64))
print('x =', X, 'pi(x) =', piX)
for h in HS:
    print('\nh =', h)
    for d in DS:
        Pd = 1
        for l in sorted(set([l for l in (2, 3) if (d * M * q) % l == 0] + [l for l in range(5, 200) if d % l == 0 and all(l % r for r in range(2, l))])):
            Pd *= l
        # radical of d*M*q (d in {1,101}): primes 2, 3 and those of d
        rad = 6 * (d if d > 1 else 1)
        phi_rad = 2 * (d - 1 if d > 1 else 1)
        w = (rad / phi_rad) * (np.gcd(m, rad) == 1)
        phid = d - 1 if d > 1 else 1
        unit = piX / phid
        worst = [0.0, 0.0, 0.0]
        for b in range(d):
            if math.gcd(b, d) != 1:
                continue
            pm = P[(P % d) == b] if d > 1 else P
            mm = (m % d) == b if d > 1 else np.ones_like(m, dtype=np.bool_)
            S_str = a_str[pm + h].sum()
            S_uni = a_uni[pm + h].sum()
            MT = (a_str[m[mm] + h] * w[mm] / logm[mm]).sum()
            MT_a = (a_full[m[mm] + h] * w[mm] / logm[mm]).sum()
            e1 = abs(S_str - MT) / unit
            e2 = abs(S_uni) / unit
            e3 = abs(S_str + S_uni - MT_a) / unit
            worst = [max(worst[0], e1), max(worst[1], e2), max(worst[2], e3)]
            if d == 1:
                mt0 = MT / unit
        print('  d=%4d  max_b|S_str-M|=%.5f  max_b|S_uni|=%.5f  max_b|S-M_a|=%.5f' % (d, worst[0], worst[1], worst[2]),
              ('  M(d=1)/pi=%.5f' % mt0) if d == 1 else '')
