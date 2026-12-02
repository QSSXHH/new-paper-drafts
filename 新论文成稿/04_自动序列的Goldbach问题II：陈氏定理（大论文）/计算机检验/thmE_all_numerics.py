# Numerical sanity check for the main term of Theorem E for automatic sequences (int64 throughout).
# Base q = 3.  a(n) = 1[lead_3(n) = 1] * 1[n = 1 mod 4]  +  Re e(s_3(n)/8).
# a_str = first term (leading digit x period 4, M = 4), a_uni = second term ((q-1)theta = 1/4, non-degenerate).
# (Re e(s_3(n)/4) would vanish on odd n, since s_3(n) = n mod 2; hence 1/8.)
# Main term: MT(x;d,b,h) = sum_{2<=m<x, m=b (d)} a_str(m+h) kappa_d(m)/log m, kappa_d(m) = P/phi(P) 1[(m,P)=1], P = rad(d M q).
import sys, math
import numpy as np

X = int(sys.argv[1]) if len(sys.argv) > 1 else 20_000_000
HS = [0, 1_000_002, 3**15 + 1, 1_000_003]
DS = [1, 5, 7, 13, 25, 101, 1001, 4999]

def primes_below(n):
    s = np.ones(n, dtype=np.bool_); s[:2] = False
    for p in range(2, int(n**0.5) + 1):
        if s[p]: s[p*p::p] = False
    return np.nonzero(s)[0].astype(np.int64)

def s3(n):
    n = n.copy(); t = np.zeros_like(n)
    while np.any(n):
        t += n % 3; n //= 3
    return t

def lead3(n):
    out = np.zeros_like(n); p = np.int64(1)
    while True:
        mask = (n >= p) & (n < 3 * p)
        out[mask] = 1
        mask2 = (n >= 2 * p) & (n < 3 * p)
        out[mask2] = 2
        if 3 * p > n.max(): break
        p *= 3
    return out

def rad(n):
    r, k, m = 1, 2, n
    while k * k <= m:
        if m % k == 0:
            r *= k
            while m % k == 0: m //= k
        k += 1
    return r * (m if m > 1 else 1)

def phi(n):
    r, k, m = n, 2, n
    while k * k <= m:
        if m % k == 0:
            r -= r // k
            while m % k == 0: m //= k
        k += 1
    if m > 1: r -= r // m
    return r

P = primes_below(X)
m = np.arange(2, X, dtype=np.int64)
logm = np.log(m.astype(np.float64))
print(f"x = {X}, pi(x) = {len(P)}")
for h in HS:
    n_all = m + h
    astr_m = ((lead3(n_all) == 1) & (n_all % 4 == 1)).astype(np.float64)
    auni_m = np.cos(np.pi * s3(n_all) / 4.0)
    np_ = P + h
    astr_p = ((lead3(np_) == 1) & (np_ % 4 == 1)).astype(np.float64)
    auni_p = np.cos(np.pi * s3(np_) / 4.0)
    print(f"\nh = {h}")
    print(" d   phi(d)  max_b|S_str-MT|/(pi/phi)  max_b|S_uni|/(pi/phi)  max_b|S-MT|/(pi/phi)  max_b|MT_a-MT|/(pi/phi)  max_b|S-MT_a|/(pi/phi)  MT(b0)/(pi/phi)")
    for d in DS:
        Pd = rad(d * 12); kap = Pd / phi(Pd)
        cop = (np.gcd(m, Pd) == 1)
        MT = np.bincount(m % d, weights=np.where(cop, astr_m * kap / logm, 0.0), minlength=d)
        MTa = np.bincount(m % d, weights=np.where(cop, (astr_m + auni_m) * kap / logm, 0.0), minlength=d)
        Sstr = np.bincount(P % d, weights=astr_p, minlength=d)
        Suni = np.bincount(P % d, weights=auni_p, minlength=d)
        bs = [b for b in range(d) if math.gcd(b, d) == 1]
        norm = len(P) / phi(d)
        e1 = max(abs(Sstr[b] - MT[b]) for b in bs) / norm
        e2 = max(abs(Suni[b]) for b in bs) / norm
        e3 = max(abs(Sstr[b] + Suni[b] - MT[b]) for b in bs) / norm
        e4 = max(abs(MTa[b] - MT[b]) for b in bs) / norm
        e5 = max(abs(Sstr[b] + Suni[b] - MTa[b]) for b in bs) / norm
        print(f"{d:5d} {phi(d):6d}  {e1:10.5f}  {e2:10.5f}  {e3:10.5f}  {e4:10.5f}  {e5:10.5f}  {MT[bs[0]]/norm:9.5f}")
