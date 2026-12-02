# Task 37 (case H): exact checks, int64.
# (1) the cut identity g_N(2^P w + v) = sum_{c in {0,1}} L_c(v) G_c(w),  L_c(v) = [carry out of v + h_lo = c] t_P(v) t_P(v + h_lo),
#     G_c(w) = t(w) t(w + h_hi + c)  (h = 2^P h_hi + h_lo), for random N and P, all n < N.
# (2) the twist lemma: for a linear phase e(n theta), the product over a cube of dimension >= 2 of C^{|eps|} e(theta X_eps) is 1
#     (alternating sum of an affine function over a cube vanishes): checked exactly with rationals theta = b/2^e.
import numpy as np, random
from fractions import Fraction
def tm(x):
    x = np.asarray(x, dtype=np.int64); s = np.zeros_like(x); m = x.copy()
    while np.any(m): s ^= (m & 1); m >>= 1
    return (1 - 2 * s).astype(np.int64)
random.seed(37); bad = 0; tot = 0
for _ in range(40):
    K = random.randint(12, 20); N = random.randrange(2 ** (K - 1), 2 ** K) & ~1; h = 2 ** K - 1 - N
    P = random.randint(1, K - 2); hlo, hhi = h % 2 ** P, h >> P
    n = np.arange(N, dtype=np.int64); w, v = n >> P, n & (2 ** P - 1)
    lhs = tm(n) * tm(n + h)
    c = ((v + hlo) >= 2 ** P).astype(np.int64)
    L = tm(v) * tm((v + hlo) % 2 ** P)
    G = tm(w) * tm(w + hhi + c)
    rhs = L * G
    bad += int(np.sum(lhs != rhs)); tot += N
print(f"(1) cut identity: {tot} values of n over 40 random (N, P): mismatches {bad}")
bad2 = 0
for _ in range(2000):
    k = random.randint(2, 6); e = random.randint(1, 30); th = Fraction(random.randrange(1, 2 ** e, 2), 2 ** e)
    a = random.randint(1, 10 ** 6); b = random.randint(0, 10 ** 6); rs = [random.randint(0, 10 ** 5) for _ in range(k)]
    tot_phase = Fraction(0)
    for mask in range(2 ** k):
        eps = [(mask >> i) & 1 for i in range(k)]
        X = a * 7 + b + sum(ei * ri for ei, ri in zip(eps, rs)) * a
        tot_phase += (-1) ** sum(eps) * th * X
    if tot_phase.denominator != 1 and tot_phase % 1 != 0: bad2 += 1
print(f"(2) cube product of e(theta X_eps), dimension 2..6: 2000 random cases, non-trivial products: {bad2}")

# (3) Lemma 3: Wiener norm ||L_c||_A on Z/2^P versus the bound 2^{s-1} prod_i (l_i+1)(2+P ln 2), s = number of runs of the P-bit word h_lo.
import math
def runs(word, P):
    bits = [(word >> i) & 1 for i in range(P)]; out = []; st = 0
    for i in range(1, P + 1):
        if i == P or bits[i] != bits[st]: out.append(i - st); st = i
    return out
worst = 0.0; rows = []
for _ in range(300):
    P = random.randint(2, 13); K = P + random.randint(4, 10)
    N = random.randrange(2 ** (K - 1), 2 ** K) & ~1; h = 2 ** K - 1 - N
    # force few runs below P in half of the cases: h_lo = a random word with <= 4 runs
    if random.random() < 0.5:
        cuts = sorted(random.sample(range(1, P), min(P - 1, random.randint(0, 3)))) if P > 1 else []
        w = 0; d = random.randint(0, 1); prev = 0
        for c_ in cuts + [P]:
            if d: w |= ((1 << (c_ - prev)) - 1) << prev
            d ^= 1; prev = c_
        h = (h >> P << P) | w | 1
    hlo = h % 2 ** P; v = np.arange(2 ** P, dtype=np.int64)
    rl = runs(hlo, P); s = len(rl)
    bound = 2 ** (s - 1) * np.prod([(l + 1) * (2 + P * math.log(2)) for l in rl])
    for c in (0, 1):
        Lc = tm(v) * tm((v + hlo) % 2 ** P) * (((v + hlo) >= 2 ** P).astype(np.int64) == c)
        mass = float(np.sum(np.abs(np.fft.fft(Lc.astype(float)))) / 2 ** P)
        worst = max(worst, mass / bound); rows.append((s, P, mass))
print(f"(3) Wiener norm of L_c: 600 cases, max mass/bound = {worst:.4f} (must be <= 1)")
for s0 in (1, 2, 3, 4):
    ms = [m for (s_, P_, m) in rows if s_ == s0 and P_ >= 10]
    if ms: print(f"    s = {s0} runs, P >= 10: max mass {max(ms):.2f}, mean {np.mean(ms):.2f}, cases {len(ms)}")

# (4) Lemma 4: the orthogonality identity  S_full(q,b) = sum_c sum_k chat_{c,k} (1/q) sum_j e(-jb/q) D(k/2^P + j/q) sum_{w<W} G_c(w) e((k/2^P + j/q) 2^P w)
#     and the kernel bound max_theta (1/q) sum_j |D_{2^P}(theta + j/q)| <= 2^P/q + 2(1 + ln q).
def dirichlet(xi, L):
    z = np.exp(2j * np.pi * xi)
    return np.where(np.abs(z - 1) < 1e-12, L + 0j, (z ** L - 1) / np.where(np.abs(z - 1) < 1e-12, 1, z - 1))
maxerr = 0.0; worstk = 0.0
for _ in range(40):
    P = random.randint(3, 7); K = P + random.randint(5, 8)
    N = random.randrange(2 ** (K - 1), 2 ** K) & ~1; h = 2 ** K - 1 - N; hlo, hhi = h % 2 ** P, h >> P
    W = random.randint(3, (N >> P)); q = random.randint(1, 3 * 2 ** P); b = random.randrange(q)
    n = np.arange(2 ** P * W, dtype=np.int64)
    direct = int(np.sum((tm(n) * tm(n + h))[n % q == b]))
    v = np.arange(2 ** P, dtype=np.int64); w = np.arange(W, dtype=np.int64); tot = 0j
    for c in (0, 1):
        Lc = (tm(v) * tm((v + hlo) % 2 ** P) * (((v + hlo) >= 2 ** P).astype(np.int64) == c)).astype(float)
        chat = np.fft.fft(Lc) / 2 ** P            # L_c(v) = sum_k chat[k] e(k v / 2^P)
        Gc = (tm(w) * tm(w + hhi + c)).astype(float)
        for k in range(2 ** P):
            if abs(chat[k]) < 1e-14: continue
            for j in range(q):
                xi = k / 2 ** P + j / q
                tot += chat[k] * np.exp(-2j * np.pi * j * b / q) / q * dirichlet(np.array(xi), 2 ** P) * np.sum(Gc * np.exp(2j * np.pi * xi * 2 ** P * w))
    maxerr = max(maxerr, abs(tot - direct))
    th = np.linspace(0, 1, 2001)
    ker = max(float(np.sum(np.abs(dirichlet(t + np.arange(q) / q, 2 ** P)))) / q for t in th)
    worstk = max(worstk, ker / (2 ** P / q + 2 * (1 + math.log(q))))
print(f"(4) orthogonality identity of Lemma 4: 40 cases, max |formula - direct| = {maxerr:.2e}; kernel / (2^P/q + 2(1+ln q)) max = {worstk:.4f}")

# (5) Lemma 5: exact split  sum_{n<y, n=b (q)} g_N(n) = sum_{k''<2^P} sum_c L_c(v_{k''}) sum_{k'} G_c(w_{k''} + q k'),  v, w of b + q k''.
bad5 = 0
for _ in range(200):
    P = random.randint(1, 8); K = P + random.randint(4, 9)
    N = random.randrange(2 ** (K - 1), 2 ** K) & ~1; h = 2 ** K - 1 - N; hlo, hhi = h % 2 ** P, h >> P
    q = random.randint(1, 4 * 2 ** P); b = random.randrange(q); y = random.randint(1, N)
    n = np.arange(b, y, q, dtype=np.int64); direct = int(np.sum(tm(n) * tm(n + h)))
    rhs = 0
    for kk in range(2 ** P):
        n0 = b + q * kk
        if n0 >= y: break
        v0, w0 = n0 % 2 ** P, n0 >> P
        kmax = (y - 1 - n0) // (q * 2 ** P) + 1           # k' = 0 .. kmax-1 with n0 + q 2^P k' < y
        ww = w0 + q * np.arange(kmax, dtype=np.int64)
        for c in (0, 1):
            Lc = int(tm(v0) * tm((v0 + hlo) % 2 ** P)) * (int(v0 + hlo >= 2 ** P) == c)
            if Lc: rhs += Lc * int(np.sum(tm(ww) * tm(ww + hhi + c)))
    bad5 += (rhs != direct)
print(f"(5) exact split of Lemma 5: 200 random (N, P, q, b, y): mismatches {bad5}")
