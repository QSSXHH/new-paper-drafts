# zeck_assembly_1_checks.py -- V7 task 57: exact checks for zeck_assembly_1.tex.  INTERNAL.
# Usage: python -I zeck_assembly_1_checks.py > zeck_assembly_1_checks.log
# Integers only.  Elements p + q*phi of Z[phi] are compared EXACTLY (sign test with integer squares); phi as a float is used
# only for the reference measures mu = F_a phi^{2-b} in C3.
#   C1  DMS Cor. 4.4 for an all-zero window [a,b), in the integer form derived in Lemma 2.1 of the module:
#       digits [a,b) of X vanish  <=>  exists (m1,m2) in Z^2 with 0 <= X - F_{b+1} m1 - F_b m2 < F_a and -phi <= m1/phi - m2 < 1.
#       The detection exponent is the TOP b of the window.  Also checks that the solution (m1,m2) is unique (injectivity mod Z^2).
#   C2  DMS Lemma 4.1 / (6.54): for u = v(X,b) < F_{b-1}, (X-u) phi mod 1 lies in A_b(0) = (-1)^b (-phi^{1-b}, phi^{-b});
#       and digits [a,b) vanish  <=>  {X phi} in J_1 = union_{u<F_a} (u phi + A_b(0)).
#   C3  two-form J_1 law: on K_m = K_m(alpha) ∩ K_m(gamma) the pair (v(k alpha, a), v(k gamma, a)) should be uniform on
#       [0,F_a)^2 (Prop. J: all arcs of J_1 have the same length), and |K_m| ~ B_s mu^2.  Generic and most-locked family members.
import random
from math import isqrt
import numpy as np

F = [0, 1]
while len(F) < 140:
    F.append(F[-1] + F[-2])          # standard Fibonacci: F[0]=0, F[1]=1, F[2]=1, F[3]=2; Zeckendorf digit i <-> F[i], i >= 2


def sgn(p, q):
    """exact sign of p + q*phi, phi = (1+sqrt5)/2, i.e. of s + q*sqrt5 with s = 2p + q."""
    s = 2 * p + q
    if q == 0:
        return (s > 0) - (s < 0)
    if s >= 0 and q > 0:
        return 1
    if s <= 0 and q < 0:
        return -1
    if s > 0 > q:
        return 1 if s * s > 5 * q * q else -1
    return 1 if 5 * q * q > s * s else -1          # s < 0 < q


def floor_zphi(p, q):
    """exact floor of p + q*phi."""
    s = 2 * p + q
    if q >= 0:
        t = isqrt(5 * q * q)
    else:
        t = -isqrt(5 * q * q) - 1
    return (s + t) // 2


def phi_pow_neg(s):
    """phi^{-s} = (-1)^s (F_{s+1} - F_s phi), as (p, q)."""
    sg = -1 if s % 2 else 1
    return sg * F[s + 1], -sg * F[s]


def digits(X):
    """Zeckendorf digits of a Python int X >= 0, as a dict {i: 1} (i >= 2)."""
    out = {}
    i = len(F) - 1
    while X > 0:
        while F[i] > X:
            i -= 1
        out[i] = 1
        X -= F[i]
        i -= 2
    return out


def window_zero(X, a, b):
    d = digits(X)
    return all(i not in d for i in range(a, b))


def v(X, lam):
    d = digits(X)
    return sum(F[i] for i in d if 2 <= i < lam)


def cor44(X, a, b):
    """number of (m1,m2) with 0 <= X - F_{b+1} m1 - F_b m2 < F_a and -phi <= m1/phi - m2 < 1 (exact)."""
    p, q = phi_pow_neg(b)                       # X/phi^b = X (p + q phi)
    m1c = floor_zphi(X * p, X * q)
    cnt = 0
    for m1 in range(m1c - 4, m1c + 5):
        # m1/phi - m2 = (-m1 - m2) + m1 phi
        base = floor_zphi(-m1, m1)              # floor(m1/phi)
        for m2 in range(base - 2, base + 3):
            P, Q = -m1 - m2, m1
            if sgn(P, Q + 1) < 0:              # value + phi >= 0 ; value + phi = P + (Q+1) phi
                continue
            if sgn(P - 1, Q) >= 0:             # value - 1 < 0
                continue
            r = X - F[b + 1] * m1 - F[b] * m2
            if 0 <= r < F[a]:
                cnt += 1
    return cnt


def C1(rng, ntest=6000):
    print("C1  DMS Cor. 4.4 (all-zero window [a,b)) in integer form, detection exponent = top b; exact arithmetic")
    bad = 0; nonuniq = 0; pos = 0
    for _ in range(ntest):
        b = rng.randint(4, 70); a = rng.randint(2, b - 1)
        X = rng.randrange(0, 2 ** rng.randint(8, 80))
        if rng.random() < 0.5:                  # force the window to vanish half of the time
            d = digits(X)
            X = sum(F[i] for i in d if not (a - 1 <= i < b + 1))   # also clear neighbours so the result stays Zeckendorf
        z = window_zero(X, a, b)
        c = cor44(X, a, b)
        pos += z
        if (c > 0) != z:
            bad += 1
        if c > 1:
            nonuniq += 1
    print(f"    {ntest} random (X, a, b), X < 2^80, 2 <= a < b <= 70; window zero in {pos} cases: mismatches {bad}, non-unique (m1,m2) {nonuniq}")


def in_A0(t_p, t_q, b):
    """exact test: t = t_p + t_q phi lies in A_b(0) = (-1)^b (-phi^{1-b}, phi^{-b})."""
    sg = -1 if b % 2 else 1
    tp, tq = sg * t_p, sg * t_q                 # (-1)^b t
    p1, q1 = phi_pow_neg(b - 1)
    p0, q0 = phi_pow_neg(b)
    return sgn(tp + p1, tq + q1) > 0 and sgn(p0 - tp, q0 - tq) > 0


def frac_centered(p, q):
    """t = (p + q phi) - round(p + q phi), as (p', q') in Z[phi]."""
    # round(x) = floor(x + 1/2) = floor(y/2) with y = (2p+1) + (2q) phi, and floor(y/2) = floor(floor(y)/2)
    n = floor_zphi(2 * p + 1, 2 * q) // 2
    return p - n, q


def C2(rng, ntest=3000):
    print("C2  DMS Lemma 4.1 at u < F_{b-1}, and the J_1 characterization (6.54); exact arithmetic")
    bad41 = 0; badJ = 0; n41 = 0
    for _ in range(ntest):
        b = rng.randint(5, 40); a = rng.randint(2, min(b - 1, 12))
        X = rng.randrange(0, 2 ** rng.randint(8, 70))
        if rng.random() < 0.5:
            d = digits(X)
            X = sum(F[i] for i in d if not (a - 1 <= i < b + 1))
        u = v(X, b)
        if u < F[b - 1]:
            n41 += 1
            tp, tq = frac_centered(0, X - u)    # (X - u) phi mod 1, centred
            if not in_A0(tp, tq, b):
                bad41 += 1
        inJ = False
        for u2 in range(F[a]):
            tp, tq = frac_centered(0, X - u2)
            if in_A0(tp, tq, b):
                inJ = True
                break
        if inJ != window_zero(X, a, b):
            badJ += 1
    print(f"    {ntest} random (X, a, b): Lemma 4.1 tested in {n41} cases, failures {bad41}; J_1 <=> zero window: mismatches {badJ}")


# ---------------- C3: numpy int64 ----------------
FIBZ = np.array(F[2:90], dtype=np.int64)        # FIBZ[i-2] = F_i


def low_and_zero(X, a, b):
    """for int64 array X: (v(X,a), digits [a,b) all zero)."""
    X = X.copy()
    low = np.zeros(X.shape, dtype=np.int64)
    ok = np.ones(X.shape, dtype=bool)
    for idx in range(len(FIBZ) - 1, -1, -1):
        Fi = FIBZ[idx]; i = idx + 2
        m = X >= Fi
        if i < a:
            low += Fi * m
        elif i < b:
            ok &= ~m
        X -= Fi * m
    return low, ok


def lowest_nonzero_digit(m):
    d = digits(int(m))
    return min(d) if d else 999


def C3(A, D, Bs, ell, kappa, bm, nfam, nlock, rng_np):
    a, b = ell - kappa, bm + kappa
    PHI = (1 + 5 ** 0.5) / 2
    mu = F[a] * PHI ** (2 - b)
    Fa = F[a]
    k = np.arange(Bs, dtype=np.int64)
    print(f"C3  two-form J_1 law: A = 2^{int(np.log2(A))}, D = 2^{int(np.log2(D))}, B_s = 2^{int(np.log2(Bs))}; kept [2,{ell}), "
          f"lowest widened window [{a},{b}) (F_a = {Fa}, mu = F_a phi^(2-b) = {mu:.5f}, B_s mu^2 = {Bs*mu*mu:.0f})")

    def member_stats(d, a1, y):
        a2 = a1 + d * y
        za_low, za = low_and_zero(k * (a1 * d), a, b)
        zg_low, zg = low_and_zero(k * (a2 * d), a, b)
        sel = za & zg
        n = int(sel.sum())
        cnt = np.zeros((Fa, Fa)); np.add.at(cnt, (za_low[sel], zg_low[sel]), 1)
        e = n / (Fa * Fa)
        chi2 = ((cnt - e) ** 2 / e).sum() if n > 0 else np.nan
        return n / (Bs * mu * mu), chi2 / (Fa * Fa - 1), int((za_low[sel] >= Fa).sum())

    def draw_member(ymax=None):
        while True:
            d = int(rng_np.integers(D + 1, 2 * D + 1)); a1 = int(rng_np.integers(A + 1, 2 * A + 1))
            if np.gcd(a1, d) == 1:
                break
        Y = max(1, A // d) if ymax is None else ymax
        y = int(rng_np.integers(1, Y + 1))
        if not (A < a1 + d * y <= 2 * A):
            y = -y
        return d, a1, y

    mems = [draw_member() for _ in range(nfam)]
    gen = [member_stats(*mm) for mm in mems]
    g = np.array(gen)
    print(f"    {nfam} random members: |K_m|/(B_s mu^2) median {np.median(g[:,0]):.3f} [min {g[:,0].min():.3f}, max {g[:,0].max():.3f}];"
          f" chi^2/df of (v(k alpha,a), v(k gamma,a)) vs uniform on [0,F_a)^2: median {np.median(g[:,1]):.2f}, max {g[:,1].max():.2f}")
    # diagnostic for the worst member: the combination L = h1 alpha + h2 gamma (|h_i| <= 300, weight r(h)^{-1}) with the
    # largest r(h)^{-1} min(1, 1/(B_s phi^{-i})), where i = lowest non-zero Zeckendorf digit of |L| (so ||L phi|| ~ phi^{-i}).
    # h1 + h2 != 0 is a NON-locked resonance (Prop. L, first part); h1 + h2 = 0 would be locked.
    w = int(np.nanargmax(g[:, 1]))
    d, a1, y = mems[w]; al, ga = a1 * d, (a1 + d * y) * d
    PHI = (1 + 5 ** 0.5) / 2
    best = (0.0, 0, 0, 0)
    for h1 in range(0, 301):
        for h2 in range(-300, 301):
            if (h1 == 0 and h2 <= 0):
                continue
            i = lowest_nonzero_digit(abs(h1 * al + h2 * ga))
            sc = min(1.0, 1.0 / (Bs * PHI ** (-i))) / (max(1, h1) * max(1, abs(h2)))
            if sc > best[0]:
                best = (sc, h1, h2, i)
    print(f"    worst random member: d = {d}, a1 = {a1}, y = {y}, chi^2/df = {g[w,1]:.2f}; most resonant h = ({best[1]},{best[2]})"
          f" ({'locked' if best[1] + best[2] == 0 else 'non-locked'}), lowest non-zero digit of |h.(alpha,gamma)| at {best[3]},"
          f" B_s phi^-i = {Bs * PHI ** (-best[3]):.3f}; J_1 resolution F_b = {F[b]}")
    # most locked members: d^2 y with the largest lowest non-zero Zeckendorf digit (||d^2 y phi|| smallest)
    cands = []
    for _ in range(4000):
        d, a1, y = draw_member()
        cands.append((lowest_nonzero_digit(d * d * abs(y)), d, a1, y))
    cands.sort(reverse=True)
    lk = [member_stats(d, a1, y) for (_, d, a1, y) in cands[:nlock]]
    lk = np.array(lk)
    print(f"    {nlock} most-locked of 4000 members (lowest non-zero digit of d^2|y| at index {cands[nlock-1][0]}..{cands[0][0]}):"
          f" |K_m|/(B_s mu^2) median {np.median(lk[:,0]):.3f} [min {lk[:,0].min():.3f}, max {lk[:,0].max():.3f}];"
          f" chi^2/df median {np.median(lk[:,1]):.2f}, max {lk[:,1].max():.2f}")


if __name__ == "__main__":
    rng = random.Random(20261130)
    C1(rng)
    C2(rng)
    rng_np = np.random.default_rng(57)
    C3(A=2 ** 14, D=2 ** 7, Bs=2 ** 20, ell=7, kappa=2, bm=10, nfam=20, nlock=6, rng_np=rng_np)
    C3(A=2 ** 16, D=2 ** 8, Bs=2 ** 20, ell=7, kappa=2, bm=10, nfam=20, nlock=6, rng_np=rng_np)
    C3(A=2 ** 14, D=2 ** 9, Bs=2 ** 21, ell=8, kappa=2, bm=12, nfam=16, nlock=6, rng_np=rng_np)
