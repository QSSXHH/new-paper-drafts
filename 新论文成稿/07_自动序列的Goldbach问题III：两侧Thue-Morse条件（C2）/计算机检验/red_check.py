# v16_red_check.py -- V16: numerical check of the expansion in Lemma red:lmm:rel (relative small moduli, every N).
# For random even N (K <= 14), coprime (m, d) with d odd >= 3, b coprime to d and y <= N:
#  (1) Delta(m,d;b,y) computed directly equals the character expansion with the frequency-0 terms removed (exact cancellation);
#  (2) every frequency with non-zero coefficient has reduced denominator q with (q,d) > 1, so odd part >= 3 (never a power of 2);
#  (3) |Delta| <= (1/(dm)) sum_{q|dm,(q,d)>1} S_y(q) + phi(d)^{-1} sum_{e|d,e>1} (1/(em)) sum_{q|em,(q,e)>1} S_y(q),
#      S_y(q) = sum_{(a,q)=1} |ghat_{[1,y)}(a/q)|  (the lemma uses sup over intervals, which is larger).
# Run: python -I v16_red_check.py   (numpy)
import math, random
from math import gcd
import numpy as np

rng = random.Random(7)


def t(n):
    return -1 if bin(n).count("1") & 1 else 1


def phi(n):
    r, x, p = n, n, 2
    while p * p <= x:
        if x % p == 0:
            while x % p == 0:
                x //= p
            r -= r // p
        p += 1
    if x > 1:
        r -= r // x
    return r


def mu(n):
    x, p, s = n, 2, 1
    while p * p <= x:
        if x % p == 0:
            x //= p
            if x % p == 0:
                return 0
            s = -s
        p += 1
    return -s if x > 1 else s


def divisors(n):
    return [k for k in range(1, n + 1) if n % k == 0]


worst_id, worst_ratio, bad_den, cases = 0.0, 0.0, 0, 0
for it in range(400):
    K = rng.randrange(8, 15)
    N = rng.randrange(1 << (K - 1), 1 << K) & ~1
    h = (1 << K) - 1 - N
    G = np.array([t(n) * t(n + h) for n in range(1 << K)], dtype=float)
    while True:
        d = rng.randrange(3, 40) | 1
        m = rng.randrange(1, 40)
        if gcd(m, d) == 1:
            break
    b = rng.randrange(1, d)
    while gcd(b, d) != 1:
        b = rng.randrange(1, d)
    y = rng.randrange(m + 1, N + 1)
    z = np.arange(1, y)
    gz = G[1:y]
    # direct
    ind1 = ((z % m == 0) & (z % d == b % d)).astype(float)
    ind2 = ((z % m == 0) & (np.gcd(z, d) == 1)).astype(float)
    delta = float((gz * (ind1 - ind2 / phi(d))).sum())

    def ghat(num, den):          # ghat_{[1,y)}(num/den)
        return complex((gz * np.exp(2j * np.pi * z * num / den)).sum())

    # expansion with frequency 0 removed
    exp_val = 0j
    dm = d * m
    for j in range(dm):
        if j % d == 0:
            continue
        beta = (j * pow(m, -1, d)) % d       # j = beta*m + kappa*d  (mod dm)
        q = dm // gcd(j, dm)
        if gcd(q, d) == 1 or (q & (q - 1)) == 0:
            bad_den += 1
        exp_val += np.exp(-2j * np.pi * beta * b / d) / dm * ghat(j, dm)
    for e in divisors(d):
        if e == 1 or mu(e) == 0:
            continue
        em = e * m
        for j in range(em):
            if j % e == 0:
                continue
            q = em // gcd(j, em)
            if gcd(q, e) == 1 or (q & (q - 1)) == 0:
                bad_den += 1
            exp_val -= mu(e) / phi(d) / em * ghat(j, em)
    worst_id = max(worst_id, abs(exp_val - delta))

    # bound (3)
    def Sy(q):
        return sum(abs(ghat(a, q)) for a in range(q) if gcd(a, q) == 1)
    bound = sum(Sy(q) for q in divisors(dm) if gcd(q, d) > 1) / dm
    for e in divisors(d):
        if e > 1:
            bound += sum(Sy(q) for q in divisors(e * m) if gcd(q, e) > 1) / (phi(d) * e * m)
    worst_ratio = max(worst_ratio, abs(delta) / bound if bound > 0 else 0)
    cases += 1
print("cases:", cases)
print("(1) max |direct - expansion without frequency 0| = %.3e" % worst_id)
print("(2) frequencies with a reduced denominator coprime to d or a power of 2:", bad_den)
print("(3) max |Delta| / bound = %.4f" % worst_ratio)
