# tw_check.py -- V10 task 42: second reading of X1 task 39 (two-sided digit weights, borrow matrices).
# Integer arithmetic and interval arithmetic (mpmath.iv) only.  Run: /e/Anaconda/python -I tw_check.py > tw_check.log
#  N1  exact check of the matrix identity H(t/X) = sum_{n<=N} h(n) e(nt/X) in Z[x]/(x^L-1) (multisets of exponents)
#  N2  L1 of H: rigorous enclosure vs (C1* b log b)^K, several N (random, rigid c b^(K-1), (c+1) b^(K-1)-1)
#  N3  rho* = sup_{||alpha|| >= 1/(m(b+1))} R(alpha)/b on a grid (evidence) vs 1 - 0.079/m^2; class (C) bound at sample theta
#  N4  b0 for alpha < delta/4 (delta = 1e-3): CG alpha', X1 alpha*, and 2 alpha' (interval bisection)
#  N5  class (B) decay at theta' = a/q2 (q2 coprime to b) vs b^K 0.91^floor((k2-k1)/w)
import math
import random
from math import gcd
import numpy as np
from mpmath import iv

iv.prec = 80


def digits(n, b, K):
    return [(n // b ** i) % b for i in range(K)]


def sb(n, b):
    s = 0
    while n:
        s += n % b
        n //= b
    return s


def intervals(Ni, beta, b):
    # I(beta,0) = {0<=d<=Ni-beta}, I(beta,1) = {Ni-beta<d<=b-1}
    return [list(range(0, Ni - beta + 1)), list(range(max(Ni - beta + 1, 0), b))]


# ---------- N1 exact identity ----------
def cyc_mul(A, B, L):
    c = np.convolve(A, B)
    out = c[:L].copy()
    out[:len(c) - L] += c[L:]
    return out


def check_identity(b, m, K, N, j1, j2, t):
    X = b ** K
    L = (m * X) // gcd(m, X)
    Lm, LX = L // m, L // X
    Nd = digits(N, b, K)
    # direct
    direct = np.zeros(L, dtype=np.int64)
    for n in range(N + 1):
        e = ((j1 * sb(n, b) + j2 * sb(N - n, b)) * Lm + n * t * LX) % L
        direct[e] += 1
    # matrix product, rows = incoming borrow, cols = outgoing borrow
    zero = np.zeros(L, dtype=np.int64)
    one = zero.copy(); one[0] = 1
    P = [[one, zero.copy()], [zero.copy(), one.copy()]]
    for i in range(K):
        M = [[None, None], [None, None]]
        for beta in (0, 1):
            I0, I1 = intervals(Nd[i], beta, b)
            for bp, I in ((0, I0), (1, I1)):
                arr = zero.copy()
                for d in I:
                    e = (j2 * (Nd[i] - beta + b * bp) * Lm + d * ((j1 - j2) * Lm + (b ** i) * t * LX)) % L
                    arr[e] += 1
                M[beta][bp] = arr
        P = [[(cyc_mul(P[r][0], M[0][c], L) + cyc_mul(P[r][1], M[1][c], L)) for c in (0, 1)] for r in (0, 1)]
    H = P[0][0]
    return bool(np.array_equal(H, direct))


# ---------- interval evaluation of H via matrices ----------
def H_iv(b, m, Nd, j1, j2, theta_num, theta_den, K, E=None):
    # theta = theta_num/theta_den exactly (rational); all phases e(k/D) with D = lcm(m, theta_den*...)
    v = [iv.mpc(1), iv.mpc(0)]
    for i in range(K):
        w = [iv.mpc(0), iv.mpc(0)]
        for beta in (0, 1):
            I = intervals(Nd[i], beta, b)
            for bp in (0, 1):
                acc = iv.mpc(0)
                for d in I[bp]:
                    # angle: j2(Ni-beta+b bp)/m + d((j1-j2)/m + b^i theta)
                    num = (j2 * (Nd[i] - beta + b * bp)) * theta_den + d * ((j1 - j2) * theta_den + m * (b ** i) * theta_num)
                    den = m * theta_den
                    num %= den
                    acc += E(num, den)
                w[bp] += v[beta] * acc
        v = w
    return v[0]


_cache = {}


def E(num, den):
    key = (num, den)
    r = _cache.get(key)
    if r is None:
        x = 2 * iv.pi * iv.mpf(num) / den
        r = iv.mpc(iv.cos(x), iv.sin(x))
        if len(_cache) < 2_000_000:
            _cache[key] = r
    return r


def L1_check(b, m, K, N, j1, j2):
    X = b ** K
    Nd = digits(N, b, K)
    tot = iv.mpf(0)
    for t in range(X):
        tot += abs(H_iv(b, m, Nd, j1, j2, t, X, K, E))
    logb = iv.log(iv.mpf(b))
    C1s_bl = 2 * iv.mpf(b) * logb + (4 - 2 * iv.log(iv.mpf(2))) * b
    bound = C1s_bl ** K
    cg = (iv.mpf(b) * logb + (3 - iv.log(iv.mpf(2))) * b) ** K
    return tot, bound, cg


def R_iv(alpha_num, alpha_den, b):
    # R(alpha) = max_L (|sum_{d<L}| + |sum_{L<=d<b}|), exact enclosure by direct sums
    best = iv.mpf(0)
    terms = [E((d * alpha_num) % alpha_den, alpha_den) for d in range(b)]
    pref = [iv.mpc(0)]
    for z in terms:
        pref.append(pref[-1] + z)
    tot = pref[-1]
    for Lc in range(b + 1):
        val = abs(pref[Lc]) + abs(tot - pref[Lc])
        if val.b > best.b:
            best = val
    return best


def main():
    rnd = random.Random(20261129)
    print("N1. exact matrix identity in Z[x]/(x^L-1)")
    allok = True
    cnt = 0
    for (b, m, K) in [(5, 3, 3), (7, 4, 3), (6, 4, 3), (10, 3, 3), (4, 6, 4)]:
        X = b ** K
        for _ in range(6):
            N = rnd.randrange(b ** (K - 1), X)
            for (j1, j2) in [(1, 0), (0, 1), (1, 1), (1, 2), (rnd.randrange(m), rnd.randrange(m))]:
                for t in [0, 1, rnd.randrange(X)]:
                    ok = check_identity(b, m, K, N, j1, j2, t)
                    cnt += 1
                    allok &= ok
    print(f"   {cnt} cases, all equal: {allok}")

    print("N2. L1 of H vs (C1* b log b)^K  [and the one-sided CG constant (C1 b log b)^K for comparison]")
    for (b, m, K, j1, j2) in [(7, 3, 3, 1, 2), (7, 3, 3, 1, 0), (10, 3, 3, 1, 1), (10, 4, 3, 1, 3)]:
        X = b ** K
        Ns = [rnd.randrange(b ** (K - 1), X), 3 * b ** (K - 1), 4 * b ** (K - 1) - 1, int('5' * K) if b == 10 else (b // 2) * (X - 1) // (b - 1)]
        for N in Ns:
            if not (b ** (K - 1) <= N < X):
                continue
            tot, bound, cg = L1_check(b, m, K, N, j1, j2)
            print(f"   b={b} m={m} K={K} (j1,j2)=({j1},{j2}) N={N} digits={digits(N,b,K)}: L1 in [{float(tot.a):.2f},{float(tot.b):.2f}]"
                  f"  bound={float(bound.b):.1f} ok={tot.b <= bound.a}  ratio L1/(C1 b log b)^K = {float((tot/cg).a):.3f}")

    print("N3. rho*: grid sup of R(alpha)/b over ||alpha|| >= x0 = 1/(m(b+1)) vs 1 - 0.079/m^2 (evidence)")
    for b in (4, 5, 10, 31):
        for m in (2, 3, 5, 7):
            D = 4000 * m * (b + 1)
            lo = D // (m * (b + 1))  # x0 * D
            worst = iv.mpf(0)
            step = max(1, (D // 2 - lo) // 3000)
            for num in list(range(lo, lo + 200)) + list(range(lo, D // 2 + 1, step)):
                r = R_iv(num, D, b)
                if r.b > worst.b:
                    worst = r
            ratio = worst / b
            print(f"   b={b:3d} m={m}: max R/b on grid = {float(ratio.b):.5f};  1-0.079/m^2 = {1-0.079/m**2:.5f};  ok={float(ratio.b) <= 1-0.079/m**2}")

    print("N4. b0 for alpha < delta/4, delta = 1e-3 (ln b0 = y): interval bisection")
    om2 = iv.mpf(1) / 4000
    for label, f in [("CG alpha'  : log(y+3)/y", lambda y: iv.log(y + 3) / y),
                     ("X1 alpha*  : log(2y+4-2log2)/y", lambda y: iv.log(2 * y + 4 - 2 * iv.log(iv.mpf(2))) / y),
                     ("2 alpha'   : 2log(y+3)/y", lambda y: 2 * iv.log(y + 3) / y)]:
        lo, hi = iv.mpf(1000), iv.mpf(10 ** 7)
        for _ in range(200):
            mid = iv.mpf(((lo + hi) / 2).mid)
            v = f(mid) - om2
            if v.a > 0:
                lo = mid
            elif v.b < 0:
                hi = mid
            else:
                break
        print(f"   {label}: ln b0 in [{float(lo.a):.1f}, {float(hi.b):.1f}], log10 b0 ~ {float((lo/iv.log(iv.mpf(10))).a):.1f}")

    print("N5. class (B): |H(theta)| at theta' = a/q2 (q2 coprime to b) vs b^K 0.91^G, G = floor((k2-k1)/w), w = ceil(log_b q2)+1")
    b, m = 11, 4   # g = gcd(4,10) = 2, J0 = {0,2}; class (B): j1-j2 in {0,2}, j2 odd
    K = 7
    X = b ** K
    for (j1, j2) in [(1, 1), (3, 1)]:
        for q2 in (3, 7, 13, 101):
            if gcd(q2, b) != 1:
                continue
            N = rnd.randrange(b ** (K - 1), X)
            Nd = digits(N, b, K)
            # theta' = 1/q2 ; theta = theta' - (j1-j2)/m
            num = 1 * m - (j1 - j2) * q2
            den = q2 * m
            val = abs(H_iv(b, m, Nd, j1, j2, num, den, K, E))
            w = math.ceil(math.log(q2, b)) + 1
            G = K // w
            bound = iv.mpf(b) ** K * iv.mpf('0.91') ** G
            print(f"   (j1,j2)=({j1},{j2}) q2={q2}: |H| <= {float(val.b):.4g}, b^K = {float(b**K):.4g}, bound b^K*0.91^{G} = {float(bound.a):.4g}, ok={val.b <= bound.a}")


def extra():
    # N2b: non-degenerate cases (g < m), classes (B) and (C); and the class-(C) bound at sample theta
    rnd = random.Random(7)
    print("N2b. L1 of H, non-degenerate (b,m): class (B) and (C)")
    for (b, m, K, j1, j2, cls) in [(7, 4, 3, 1, 0, "C"), (7, 4, 3, 1, 1, "B"), (11, 3, 3, 1, 2, "C"), (11, 3, 3, 1, 1, "B"), (11, 3, 3, 0, 1, "C")]:
        X = b ** K
        for N in [rnd.randrange(b ** (K - 1), X), 2 * b ** (K - 1), 3 * b ** (K - 1) - 1, (b // 2) * (X - 1) // (b - 1)]:
            tot, bound, cg = L1_check(b, m, K, N, j1, j2)
            print(f"   b={b} m={m} K={K} (j1,j2)=({j1},{j2}) class {cls} N={N} digits={digits(N,b,K)}: L1 in [{float(tot.a):.2f},{float(tot.b):.2f}]"
                  f"  bound={float(bound.b):.1f} ok={tot.b <= bound.a}  L1/X^(1+alpha') = {float((tot/cg).a):.3f}")
    print("N3b. class (C): |H(theta)| <= b^K (1-0.079/m^2)^floor(K/2) at random rational theta")
    worst = 0.0
    for (b, m, K, j1, j2) in [(7, 4, 6, 1, 0), (11, 3, 6, 1, 2), (10, 4, 6, 1, 3), (5, 3, 8, 2, 0)]:
        for _ in range(40):
            N = rnd.randrange(b ** (K - 1), b ** K)
            Nd = digits(N, b, K)
            den = rnd.randrange(2, 10 ** 6)
            num = rnd.randrange(den)
            val = abs(H_iv(b, m, Nd, j1, j2, num, den, K, E))
            bound = iv.mpf(b) ** K * (1 - iv.mpf('0.079') / m ** 2) ** (K // 2)
            r = float((val / bound).b)
            worst = max(worst, r)
            assert val.b <= bound.a
    print(f"   160 samples, all within the bound; max |H|/bound = {worst:.4f}")


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1 and sys.argv[1] == "extra":
        extra()
    else:
        main()
        extra()
