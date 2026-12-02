# fb_numerics.py -- V10 task 41 (forbidden blocks, matrix Fourier bounds).  Integer / rational / interval arithmetic only.
# Run: /e/Anaconda/python -I fb_numerics.py > fb_numerics.log
#  A. Aho-Corasick automaton for (b, W): live states, counts, Perron bounds (Collatz-Wielandt, exact rationals),
#     the bounds w_s in [1-m/b, 1] (checked on integer counts), lambda >= b-|W|, and the L1 step constant Gamma/lambda.
#  B. L1 check for toy cases: rigorous enclosure of sum_t |hat1_K(t/b^K)| (mpmath.iv) against the bound.
#  C. random digit sets of size b/2: exact E4 of the +-1 indicator, rigorous lower bound for the per-digit L1, exponent.
#  D. b0 for alpha_{b,W} <= log(log b + kappa)/log b < omega/2, interval bisection.
import sys
from fractions import Fraction
import random
from mpmath import iv

iv.prec = 80


def ac_automaton(b, W):
    """States: live prefixes of words in W (tuples).  delta[s][d] = state or None (dead)."""
    W = [tuple(w) for w in W]
    Wset = set(W)
    pref = set([()])
    for w in W:
        for i in range(1, len(w) + 1):
            pref.add(w[:i])

    def has_factor_in_W(x):
        for i in range(len(x)):
            for j in range(i + 1, len(x) + 1):
                if x[i:j] in Wset:
                    return True
        return False

    live = sorted([p for p in pref if not has_factor_in_W(p)], key=lambda p: (len(p), p))
    idx = {p: i for i, p in enumerate(live)}
    delta = []
    for p in live:
        row = []
        for d in range(b):
            x = p + (d,)
            # dead if some suffix of x is in W
            dead = any(x[i:] in Wset for i in range(len(x)))
            if dead:
                row.append(None)
                continue
            # longest suffix of x that is a prefix of a word
            nxt = ()
            for i in range(len(x)):
                if x[i:] in pref:
                    nxt = x[i:]
                    break
            row.append(idx[nxt])
        delta.append(row)
    return live, delta


def count_matrix(b, delta):
    n = len(delta)
    A = [[0] * n for _ in range(n)]
    for s in range(n):
        for d in range(b):
            t = delta[s][d]
            if t is not None:
                A[s][t] += 1
    return A


def matvec(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def part_A(b, W, nmax=40):
    live, delta = ac_automaton(b, W)
    A = count_matrix(b, delta)
    n = len(live)
    E = [set(d for d in range(b) if delta[s][d] != 0) for s in range(n)]  # digits not leading to the root (incl. dead)
    m = max(len(e) for e in E)
    LW = sum(len(w) for w in W)
    # counts c_s(k) = e_s^T A^k 1
    c = [1] * n
    ok_w = True
    for k in range(nmax):
        c2 = matvec(A, c)
        # w-bounds on counts: c_s <= c_root, and c_s(k+1) >= (b - m_s) c_root(k)
        for s in range(n):
            if c2[s] > c2[0]:
                ok_w = False
            if c2[s] < (b - len(E[s])) * c[0]:
                ok_w = False
        c_prev, c = c, c2
    # Collatz-Wielandt bounds for lambda with the positive vector c
    Ac = matvec(A, c)
    lo = min(Fraction(Ac[s], c[s]) for s in range(n))
    hi = max(Fraction(Ac[s], c[s]) for s in range(n))
    lam_lo = iv.mpf(lo.numerator) / lo.denominator
    lam_hi = iv.mpf(hi.numerator) / hi.denominator
    logb = iv.log(iv.mpf(b))
    bb = iv.mpf(b)
    # Gamma <= lambda log b + (m log b + (3 - log2 + 2m) b) * b/(b-m)
    extra = (m * logb + (3 - iv.log(iv.mpf(2)) + 2 * m) * bb) * bb / (bb - m)
    ratio_hi = logb + extra / lam_lo            # Gamma/lambda upper bound
    alpha_hi = iv.log(ratio_hi) / logb
    # G8 reference for comparison (Nath's constant): log((log b + 3) b/(b-1))/log b
    alphaG8 = iv.log((logb + 3) * bb / (bb - 1)) / logb
    print(f"A. b={b} W={W}: |T|={n} (L_W={LW}, bound 1+L_W={1+LW}), m=max|E_s|={m}, |W|={len(W)}")
    print(f"   lambda in [{float(lo):.6f}, {float(hi):.6f}]  (b-|W| = {b-len(W)}; check lambda >= b-|W|: {lo >= b-len(W)})")
    print(f"   integer checks c_s(k)<=c_root(k) and c_s(k+1)>=(b-m_s)c_root(k) for k<{nmax}: {ok_w}")
    print(f"   Gamma/lambda <= {float(ratio_hi.b):.6f}  ; log b = {float(logb.a):.6f}")
    print(f"   alpha_(b,W) <= {float(alpha_hi.b):.6f}   (G8/Nath alpha_b = {float(alphaG8.a):.6f})")
    return live, delta, A, m, lam_lo, lam_hi


def part_B(b, W, K):
    live, delta, A, m, lam_lo, lam_hi = part_A(b, W, nmax=30)
    n = len(live)
    X = b ** K
    # precompute e(j/X) as complex intervals
    twopi = 2 * iv.pi
    E = [iv.mpc(iv.cos(twopi * j / X), iv.sin(twopi * j / X)) for j in range(X)]
    # digit lists per (s,t)
    trans = [[[] for _ in range(n)] for _ in range(n)]
    for s in range(n):
        for d in range(b):
            t = delta[s][d]
            if t is not None:
                trans[s][t].append(d)
    total = iv.mpf(0)
    for t in range(X):
        v = [iv.mpc(0)] * n
        v[0] = iv.mpc(1)
        for i in range(K - 1, -1, -1):  # top digit first, weight b^i
            step = (t * b ** i) % X
            w = [iv.mpc(0)] * n
            for s in range(n):
                for s2 in range(n):
                    ds = trans[s][s2]
                    if not ds:
                        continue
                    acc = iv.mpc(0)
                    for d in ds:
                        acc += E[(d * step) % X]
                    w[s2] += v[s] * acc
            v = w
        val = sum(v, iv.mpc(0))
        total += abs(val)
    logb = iv.log(iv.mpf(b))
    bb = iv.mpf(b)
    extra = (m * logb + (3 - iv.log(iv.mpf(2)) + 2 * m) * bb) * bb / (bb - m)
    Gamma_hi = lam_hi * logb + extra
    bound = Gamma_hi ** K * bb / (bb - m)
    print(f"B. b={b} W={W} K={K}: sum_t |hat1_K(t/b^K)| in [{float(total.a):.6f}, {float(total.b):.6f}]")
    print(f"   bound Gamma^K b/(b-m) = {float(bound.b):.1f} ; (lambda log b)^K = {float(((lam_lo*logb)**K).a):.1f} ; #S_K = {sum(matvec_pow(A,K))}")
    print(f"   check enclosure <= bound: {total.b <= bound.a}")


def matvec_pow(A, K):
    n = len(A)
    c = [1] * n
    for _ in range(K):
        c = matvec(A, c)
    return [c[0]]


def E4_int(h):
    # h: list of +-1 on 0..b-1 ; E4 = sum_s (sum_{d1+d2=s} h h)^2, exact.
    # For b > 4096 use numpy int64 convolution (exact: |G(s)| <= b, sum G^2 <= 2 b^3 < 2^63 for b <= 10^6).
    if len(h) > 4096:
        import numpy as np
        a = np.array(h, dtype=np.int64)
        G = np.convolve(a, a)
        assert int(np.abs(G).max()) <= len(h)
        return int((G * G).sum())
    b = len(h)
    G = [0] * (2 * b - 1)
    for i in range(b):
        hi = h[i]
        for j in range(b):
            G[i + j] += hi * h[j]
    return sum(g * g for g in G)


def part_C(bs, seed=20261129):
    rnd = random.Random(seed)
    print("C. random digit sets D of size b/2 (product sets D^K): exact E4(h), h = 2*1_D - 1")
    for b in bs:
        D = set(rnd.sample(range(b), b // 2))
        h = [1 if d in D else -1 for d in range(b)]
        e4 = E4_int(h)
        bb = iv.mpf(b)
        logb = iv.log(bb)
        # per-digit shifted L1 >= b^{5/2}/(2 sqrt2 sqrt E4) - (b log b + (3 - log 2) b)/2
        lower = bb ** 2.5 / (2 * iv.sqrt(iv.mpf(2)) * iv.sqrt(iv.mpf(e4))) - (bb * logb + (3 - iv.log(iv.mpf(2))) * bb) / 2
        # exponent: alpha_D >= log(lower/(b/2))/log b ; upper alpha_D <= log(sqrt2 * b^{1/2})/log b
        if lower.a > 0:
            alo = iv.log(lower / (bb / 2)) / logb
            alo_s = f"{float(alo.a):.4f}"
        else:
            alo_s = "n/a (lower bound <= 0)"
        ahi = iv.log(iv.sqrt(iv.mpf(2)) * iv.sqrt(bb)) / logb
        print(f"   b={b:5d}: E4(h)/b^2 = {e4/b**2:.4f} (random-sign value 2 - 1/b); per-digit L1 >= {float(lower.a):.1f} "
              f"(b^1.5/4 = {b**1.5/4:.1f}); alpha_D in [{alo_s}, {float(ahi.b):.4f}]")


def part_D(delta=Fraction(1, 1000)):
    print("D. b0 from log(y + kappa) = (omega/2) y, y = log b, omega = delta/2 (interval bisection)")
    omega = iv.mpf(delta.numerator) / delta.denominator / 2
    ln10 = iv.log(iv.mpf(10))
    for label, kappa in [("G8/Nath kappa=3", iv.mpf(3)), ("W={a0}: m=1", 3 - iv.log(iv.mpf(2)) + 2),
                         ("m=10", 3 - iv.log(iv.mpf(2)) + 20), ("m=100", 3 - iv.log(iv.mpf(2)) + 200),
                         ("m=1000", 3 - iv.log(iv.mpf(2)) + 2000), ("m=10^4", 3 - iv.log(iv.mpf(2)) + 20000)]:
        lo, hi = iv.mpf(10), iv.mpf(10 ** 7)
        # f(y) = (omega/2) y - log(y + kappa): negative at lo, positive at hi; find root y0
        for _ in range(200):
            mid = (lo + hi) / 2
            mid = iv.mpf(mid.mid)
            f = (omega / 2) * mid - iv.log(mid + kappa)
            if f.b < 0:
                lo = mid
            elif f.a > 0:
                hi = mid
            else:
                break
        print(f"   {label:16s}: log10 b0 in [{float((lo/ln10).a):.6g}, {float((hi/ln10).b):.6g}]")


if __name__ == "__main__":
    for b, W in [(20, [(3, 5)]), (100, [(3, 5)]), (100, [(1, 2), (2, 1), (3, 3, 3)]), (1000, [(0, 1), (7,), (4, 4, 4, 4)]),
                 (10 ** 5, [(1, 2, 3), (3, 2, 1), (5, 5)])]:
        part_A(b, W, nmax=30)
    part_B(20, [(3, 5)], 3)
    part_B(16, [(1, 2), (2, 1), (3, 3, 3)], 3)
    part_C([64, 256, 1024, 4096, 16384, 65536])
    part_D()
    sys.stdout.flush()
