# V17, task 3: independent numerical checks for V15's FL module (fl:).  numpy only; memory < 1 GB.
# Run: python -I v17_fl_checks.py > v17_fl_checks.log
import math, random, sys
from math import gcd
import numpy as np

def tm_array(M):
    """t(n) for 0 <= n < M as int8 array (+-1)."""
    t = np.ones(1, dtype=np.int8)
    while len(t) < M:
        t = np.concatenate([t, -t])
    return t[:M]

def stretches(h, K):
    out, i = [], 0
    while i < K:
        b = (h >> i) & 1; j = i
        while j < K and ((h >> j) & 1) == b: j += 1
        out.append((i, j - i, b)); i = j
    return out

def activity(h, K):
    return sum(1 for i in range(K - 1) if ((h >> i) & 1) != ((h >> (i + 1)) & 1))

def Phi(theta, s, l):
    tot = 2.0 ** -l
    for j in range(l):
        x = (2.0 ** (s + j + 1) * theta) % 1.0
        d = min(x, 1 - x)
        L = l - j - 1
        tot += 2.0 ** (-j - 1) * (min(1.0, 2.0 ** (-L) / (2 * d)) if d > 1e-15 else 1.0)
    return tot

def Phi_exact(b, q, s, l):
    """Phi_{s,l}(b/q) with exact distances (q odd or any)."""
    tot = 2.0 ** -l
    for j in range(l):
        r = (pow(2, s + j + 1, q) * b) % q
        d = min(r, q - r) / q
        L = l - j - 1
        tot += 2.0 ** (-j - 1) * (min(1.0, 2.0 ** (-L) / (2 * d)) if r != 0 else 1.0)
    return tot


def diameter(P, ndir=1024):
    """max |P[b]-P[a]| over all pairs; returns an UPPER bound within factor 1/cos(pi/(2 ndir)) of the truth
    (width in ndir directions over [0,pi)); exact up to 1.2e-6 relative for ndir=1024."""
    X = np.real(P).astype(np.float64); Y = np.imag(P).astype(np.float64)
    best = 0.0
    angs = np.pi * np.arange(ndir) / ndir
    for k in range(0, ndir, 64):
        a = angs[k:k + 64]
        proj = np.outer(X, np.cos(a)) + np.outer(Y, np.sin(a))
        best = max(best, float(np.max(proj.max(axis=0) - proj.min(axis=0))))
    return best / math.cos(math.pi / (2 * ndir))

def E(l):
    return 2.0 ** -l * (2 * l * (l + 1) + 1)

rnd = random.Random(2026)

# ---------------------------------------------------------------------------------------------
print("== A. Lemma fl:lmm:F2int and Corollary L2N (U^2 norm of g on Z/2^K) ==")
K = 16; M = 1 << K
t = tm_array(2 * M)
worst_u2 = 0; worst_int = 0
C2 = (32 / 17) ** (1 / 12); c2 = math.log2(32 / 17) / 12
for trial in range(40):
    kind = trial % 4
    if kind == 0: h = rnd.randrange(M)
    elif kind == 1: h = int(("0" * rnd.randint(1, 4) + "1" * rnd.randint(1, 4)) * 8, 2) % M
    elif kind == 2: h = rnd.choice([5, 2**9 + 3, 2**12 - 1, 0, 1, (1 << 15) | 7])
    else: h = sum((rnd.random() < 0.15) << i for i in range(K)) ^ rnd.randrange(2)
    n = np.arange(M)
    g = (t[n].astype(np.int64) * t[n + h]).astype(np.float64)
    fh = np.fft.fft(g) / M
    u2 = (np.sum(np.abs(fh) ** 4)) ** 0.25
    A = activity(h, K)
    worst_u2 = max(worst_u2, u2 / (C2 * 2 ** (-c2 * A)))
    # sup over intervals of |sum_{n in I} g(n) e(n theta)| at random theta: = max |P(b)-P(a)| over prefix sums
    for _ in range(3):
        th = rnd.random()
        P = np.concatenate([[0], np.cumsum(g * np.exp(2j * np.pi * n * th))])
        # sup |P(b)-P(a)| <= 2 max|P - centre|; exact sup via max over pairs is O(M^2); use max over sampled a + all b
        best = diameter(P)
        worst_int = max(worst_int, best / (C2 * (3 + K) * 2 ** (K - c2 * A)))
print(f"K={K}: max ||g||_U2 / (C2 2^(-c2 A(h))) = {worst_u2:.4f}  (Cor L2N, claim <= 1)")
print(f"K={K}: max sup_I|ghat_I| / (C2 (3+K) 2^(K - c2 A(h))) = {worst_int:.4f}  (F2int, claim <= 1)")

# ---------------------------------------------------------------------------------------------
print()
print("== B. Lemma fl:lmm:split, interval form (brute force) ==")
viol = 0; tests = 0; maxratio = 0
for K in (12, 13, 14):
    M = 1 << K
    t = tm_array(2 * M)
    n = np.arange(M)
    for trial in range(25):
        # h with several long stretches
        bits, b = [], rnd.randrange(2)
        while len(bits) < K:
            l = rnd.choice([1, 1, 2, 3, 4, 5, 6, 7])
            bits += [b] * l; b ^= 1
        bits = bits[:K]
        h = sum(bits[i] << i for i in range(K))
        g = (t[n].astype(np.int64) * t[n + h]).astype(np.float64)
        st = [x for x in stretches(h, K) if x[1] >= 2]
        rnd.shuffle(st)
        U = st[:rnd.randint(1, max(1, len(st)))]
        # also allow cut stretches (sub-intervals of a stretch)
        U2 = []
        for (s, l, bb) in U:
            if l >= 4 and rnd.random() < 0.4:
                a0 = rnd.randint(0, l - 2); a1 = rnd.randint(a0 + 2, l)
                U2.append((s + a0, a1 - a0, bb))
            else:
                U2.append((s, l, bb))
        for _ in range(6):
            q = rnd.randint(3, 400); a = rnd.randrange(1, q)
            th = a / q
            P = np.concatenate([[0], np.cumsum(g * np.exp(2j * np.pi * n * th))])
            best = diameter(P)
            bound = (len(U2) + 1) ** 2 * M * math.prod(Phi(th, s, l) for (s, l, _) in U2)
            tests += 1
            maxratio = max(maxratio, best / bound)
            if best > bound * (1 + 1e-9): viol += 1
print(f"tests={tests}, violations={viol}, max sup_I|ghat_I|/bound = {maxratio:.4f}  (claim <= 1)")
# sharper: is (|U|+1)^2 needed? ratio against the full-interval constant 1
maxr_full = 0
for K in (12, 13):
    M = 1 << K; t = tm_array(2 * M); n = np.arange(M)
    for trial in range(15):
        h = rnd.randrange(M)
        g = (t[n].astype(np.int64) * t[n + h]).astype(np.float64)
        U = [x for x in stretches(h, K) if x[1] >= 2]
        for _ in range(5):
            q = rnd.randint(3, 300); th = rnd.randrange(1, q) / q
            P = np.concatenate([[0], np.cumsum(g * np.exp(2j * np.pi * n * th))])
            best = diameter(P)
            bound1 = M * math.prod(Phi(th, s, l) for (s, l, _) in U)
            maxr_full = max(maxr_full, best / bound1 if bound1 > 0 else 0)
print(f"(for comparison) max sup_I|ghat_I| / (2^K prod Phi) without the factor (|U|+1)^2: {maxr_full:.4f}")

# ---------------------------------------------------------------------------------------------
print()
print("== C. Theorem fl:thm:cluster (exact Phi-sum over odd q' in [2^m,2^{m+1})) ==")
worst = 0; ncase = 0
for m in range(3, 10):
    J = 2 * m + 2
    for trial in range(12):
        sigma0 = rnd.randrange(0, 6)
        # disjoint stretches inside [sigma0, sigma0+J)
        U, pos = [], sigma0 + rnd.randrange(0, 2)
        while pos < sigma0 + J:
            l = rnd.randint(1, max(1, min(J, 3 + trial)))
            if pos + l > sigma0 + J: l = sigma0 + J - pos
            if l >= 1 and rnd.random() < 0.8: U.append((pos, l))
            pos += l + rnd.choice([0, 0, 1])
        if not U: U = [(sigma0, J)]
        lhs = 0.0
        for qq in range(2 ** m + 1 if 2 ** m % 2 == 0 else 2 ** m, 2 ** (m + 1), 2):
            acc = 0.0
            for b in range(1, qq):
                if gcd(b, qq) != 1: continue
                p = 1.0
                for (s, l) in U: p *= Phi_exact(b, qq, s, l)
                acc += p
            lhs += acc / qq
        rhs = 2 ** (m + 3) * math.prod(E(l) for (_, l) in U)
        worst = max(worst, lhs / rhs); ncase += 1
print(f"cases={ncase}, max LHS/RHS = {worst:.4f}  (claim <= 1)")
# adversarial: one stretch filling the whole window, shifted to sigma0=0, m=9
for m in (6, 8, 10):
    J = 2 * m + 2
    for U in ([(0, J)], [(0, J // 2), (J // 2, J - J // 2)], [(1, J - 1)]):
        lhs = 0.0
        for qq in range(2 ** m + 1, 2 ** (m + 1), 2):
            lhs += sum(math.prod(Phi_exact(b, qq, s, l) for (s, l) in U) for b in range(1, qq) if gcd(b, qq) == 1) / qq
        rhs = 2 ** (m + 3) * math.prod(E(l) for (_, l) in U)
        print(f"  m={m}, U={U}: LHS={lhs:.4e}, RHS={rhs:.4e}, ratio={lhs/rhs:.4f}")

# ---------------------------------------------------------------------------------------------
print()
print("== D. Constants: E(l) <= 2^{-4l/5} for l >= 80; eta*; eta=1.5e-4 checks ==")
first = next(l for l in range(1, 200) if all(E(k) <= 2 ** (-0.8 * k) for k in range(l, 400)))
print("smallest l1 with E(l) <= 2^{-4l/5} for all l>=l1 (checked to 400):", first)
c2 = math.log2(32 / 17) / 12
best = (0, None)
for l1 in range(2, 400):
    kap = math.log2(2 * l1 * l1 + 2 * l1 + 1) / l1
    if kap >= 0.5: continue
    val = (2 - 1 / (1 - kap)) / (2 * l1)
    if val > best[0]: best = (val, l1, kap)
print(f"max_l1 (2-1/(1-kappa))/(2 l1) = {best[0]:.6e} at l1={best[1]} (kappa={best[2]:.4f}); eta* = c2 * that = {c2*best[0]:.4e}")
# kappa monotone decreasing beyond l1?
kk = [math.log2(2 * l * l + 2 * l + 1) / l for l in range(3, 400)]
print("kappa(l) decreasing for 3<=l<400:", all(kk[i] > kk[i + 1] for i in range(len(kk) - 1)))
eta = 1.5e-4
print(f"1.1*eta = {1.1*eta:.4e} < c2/401 = {c2/401:.4e}: {1.1*eta < c2/401};  c2/256 = {c2/256:.4e}")
# Theorem W constants
c = 0.15
print(f"W: c2(1-eta)/(2.5c) = {c2*(1-1e-3)/(2.5*c):.4f} vs 1.2c = {1.2*c:.3f}")
# case (ii) actual density with l1=80: short stretches cover >= 0.625m of 2m+2 -> A(h) >= K*0.625/(2*80)
print(f"case (ii) gives A(h) >= K*{0.625/160:.5f} = K/{160/0.625:.0f}  (module states K/401)")

# ---------------------------------------------------------------------------------------------
print()
print("== E. Remark fl:rmk:pow2: dyadic moduli are not negligible ==")
K = 20; M = 1 << K
t = tm_array(2 * M); n = np.arange(M)
for name, h in [("h=5", 5), ("h=2^9+3", 2 ** 9 + 3), ("h=0101..", int("01" * 9, 2)), ("h=0", 0), ("h=2^19-1", 2 ** 19 - 1)]:
    g = (t[n].astype(np.int64) * t[n + h]).astype(np.float64)
    row = []
    for v in range(1, 11):
        S = g.reshape(-1, 2 ** v).sum(axis=0)          # S[r] = sum_{n == r mod 2^v} g(n)
        F = np.fft.fft(S)                              # F[k] = sum_r S[r] e(-rk/2^v)
        odd = np.abs(F[1::2])                          # |ghat(a/2^v)| for odd a (conjugate symmetric)
        row.append(odd.sum() / 2 ** v / M)
    print(f"{name:10s} v=1..10: " + " ".join(f"{x:.3f}" for x in row) + f"   sum={sum(row):.3f}")

# ---------------------------------------------------------------------------------------------
print()
print("== F. Relative Type I bracket kills frequencies of odd part 1 ==")
# For odd d, m with (m,d)=1 and f(z)=e(z a/2^v): over complete periods, the relative bracket vanishes.
bad = 0
for _ in range(200):
    v = rnd.randint(1, 6); a = rnd.randrange(1, 2 ** v, 2)
    d = rnd.randrange(3, 40, 2); m = rnd.randint(1, 24)
    if gcd(m, d) != 1: continue
    c = rnd.randrange(d)
    while gcd(c, d) != 1: c = rnd.randrange(d)
    X = 2 ** v * m * d * 3
    z = np.arange(0, X, m)
    f = np.exp(2j * np.pi * z * a / 2 ** v)
    lhs = f[(z % d) == c].sum()
    phi = sum(1 for r in range(d) if gcd(r, d) == 1)
    cop = np.array([gcd(int(zz), d) == 1 for zz in z])
    br = lhs - f[cop].sum() / phi
    if abs(br) > 1e-8: bad += 1
print("non-vanishing relative brackets for pure dyadic frequencies (complete periods):", bad)
