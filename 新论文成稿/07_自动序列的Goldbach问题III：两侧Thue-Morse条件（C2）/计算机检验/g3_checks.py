# v16_g3_checks.py -- V16, independent numerical checks for the second reading of the transfer steps of Part III (G3).
# Written from scratch; exact integer arithmetic except where noted (FFT for Gowers U^2/U^3 norms, float64).
#  (1) (T.1)/(T.2): t_rho(floor(Y)+s) t_rho(floor(Y + h/2^M)+s) = u_{omega,delta(Y)}(floor(Y)+s), random tests.
#  (2) the matrices B^{(eta)}_lambda(theta): product of M_0/M_1 equals the interval sums of u_{H,c}(y) e(y theta); and the
#      aligned-block identity used for (F.1).
#  (3) the Gowers identity with corner carries: sum_{c,s}|Gamma^x(c;delta;s)|^2 = sum_{n,r} prod_{eps in {0,1}^{m+2}} u_{omega,delta_{eps0}}(n+eps.r),
#      and the Gowers--Cauchy--Schwarz bound by max_c ||u_{omega,c}||_{U^{m+2}}^{2^{m+2}}.
#  (4) the constants of Lemma tr:lmm:L2Nu for small rho: ||u_{omega,c}||_{U^2}^4 <= C_2 2^{-4 c_2 A(omega)} (c_2=0.0760, C_2=1.111),
#      ||u_{omega,c}||_{U^3}^8 <= C_3 2^{-8 c_3 A(omega)} (c_3=0.0419, C_3=1.091).
#  (5) (B.1): containment of W_nu in the window [(m+1)mu, lambda) for the parameters of Prop 2.1 / Prop T_x.
#  (6) |[0,T) \ G^x| <= 3 (Beatty boxes with the carry bit).
# Run: python -I v16_g3_checks.py      (numpy needed)
import sys
import random
import math
import cmath
import numpy as np

rng = random.Random(20261130)
sys.stdout.reconfigure(encoding="utf-8", errors="replace")


def t(n):
    return -1 if bin(n).count("1") & 1 else 1


def tr(n, r):                      # t_r(n) = t(n mod 2^r)
    return t(n & ((1 << r) - 1))


def u(omega, c, y, rho):           # truncated window function on Z/2^rho
    return tr(y, rho) * tr(y + omega + c, rho)


def activity(omega, rho):
    w = [(omega >> i) & 1 for i in range(rho)]
    return sum(1 for i in range(rho - 1) if w[i] != w[i + 1])


# ---------------- (1) (T.1)/(T.2)
bad = 0
for it in range(20000):
    K = rng.randrange(20, 80)
    N = rng.randrange(1 << (K - 1), 1 << K) & ~1
    h = (1 << K) - 1 - N
    M = rng.randrange(1, K)             # M = (m+1) mu
    rho = rng.randrange(1, 20)
    X = rng.randrange(0, 1 << (K + 10))  # numerator of Y = X / 2^M (X = n alpha + beta + eps0 r0 alpha)
    s = rng.randrange(-(1 << 30), 1 << 30)
    fY = X >> M
    fYh = (X + h) >> M                   # floor(Y + h/2^M)
    omega = (h >> M) & ((1 << rho) - 1)
    delta = 1 if (X & ((1 << M) - 1)) + (h & ((1 << M) - 1)) >= (1 << M) else 0   # [{Y} >= 1 - phi]
    assert fYh == fY + (h >> M) + delta                                              # (T.1)
    lhs = tr(fY + s, rho) * tr(fYh + s, rho)
    rhs = u(omega, delta, (fY + s) % (1 << rho), rho)
    if lhs != rhs:
        bad += 1
print("(1) (T.1) exact and (T.2) factor identity: 20000 random cases, failures:", bad)

# ---------------- (2) B matrices and the block identity
def e(x):
    return cmath.exp(2j * math.pi * x)


def Bmat(eta_bits, theta):
    B = np.eye(2, dtype=complex)
    for i, b in enumerate(eta_bits):          # eta_0 first (least significant)
        ph = e((2 ** i) * theta)
        if b == 0:
            Mi = np.array([[1 + ph, -1], [0, -ph]], dtype=complex)
        else:
            Mi = np.array([[-1, 0], [-ph, 1 + ph]], dtype=complex)
        B = Mi @ B
    return B


maxerr = 0.0
for it in range(300):
    lam = rng.randrange(1, 11)
    H = rng.randrange(0, 1 << lam)
    theta = rng.random()
    bits = [(H >> i) & 1 for i in range(lam)]
    B = Bmat(bits, theta)
    for c in (0, 1):
        direct = np.zeros(2, dtype=complex)
        for y in range(1 << lam):
            cout = 1 if y + H + c >= (1 << lam) else 0
            direct[cout] += u(H, c, y, lam) * e(y * theta)
        maxerr = max(maxerr, abs(direct[0] - B[0, c]), abs(direct[1] - B[1, c]))
print("(2a) B^{(eta)} entries = interval sums of u_{H,c}(y)e(y theta): max error %.2e (300 random cases)" % maxerr)
maxerr = 0.0
for it in range(200):
    K = rng.randrange(8, 20)
    N = rng.randrange(1 << (K - 1), 1 << K) & ~1
    h = (1 << K) - 1 - N
    j = rng.randrange(1, K)
    uu = rng.randrange(0, 1 << (K - j + 2))
    theta = rng.random()
    lhs = sum(t(uu * 2 ** j + n) * t(uu * 2 ** j + n + h) * e(theta * n) for n in range(1 << j))
    B = Bmat([(h >> i) & 1 for i in range(j)], theta)
    rhs = t(uu) * sum(t(uu + (h >> j) + cp) * B[cp, 0] for cp in (0, 1))
    maxerr = max(maxerr, abs(lhs - rhs))
print("(2b) aligned-block identity of (F.1): max error %.2e (200 random cases)" % maxerr)

# ---------------- (3) Gowers identity with corner carries (m = 1, k = m + 2 = 3)
def uvec(omega, c, rho):
    y = np.arange(1 << rho)
    tt = np.array([t(v) for v in range(1 << rho)])
    return tt * tt[(y + omega + c) % (1 << rho)]


def gowers_power(f, k):
    """sum over n, r_1..r_k of prod_{eps} f(n + eps.r)  (f real, periodic of length P), exact integer arithmetic."""
    P = len(f)
    g = {(): f.astype(np.int64)}
    # iterate: D_r g(n) = g(n) g(n + r); E over r of products -> recursion over dimension
    def rec(fun, kk):
        if kk == 0:
            return int(fun.sum())
        tot = 0
        for r in range(P):
            tot += rec(fun * np.roll(fun, -r), kk - 1)
        return tot
    return rec(f.astype(np.int64), k)


rho = 4
P = 1 << rho
worst_rel = 0.0
for it in range(12):
    omega = rng.randrange(P)
    d0, d1 = rng.randrange(2), rng.randrange(2)
    f = {0: uvec(omega, d0, rho), 1: uvec(omega, d1, rho)}     # corner function depends on eps0 only
    # LHS: sum_{c, s in Z/P} |Gamma(c; s)|^2, Gamma(c;s) = sum_k prod_{eps0,eps1} f[eps0](k + eps0 c + eps1 s)
    lhs = 0
    for c in range(P):
        for s_ in range(P):
            k = np.arange(P)
            G = (f[0][k] * f[0][(k + s_) % P] * f[1][(k + c) % P] * f[1][(k + c + s_) % P]).sum()
            lhs += int(G) ** 2
    # RHS: sum_{n, r0, r1, r2} prod_{eps in {0,1}^3} f[eps0](n + eps0 r0 + eps1 r1 + eps2 r2)
    rhs = 0
    n = np.arange(P)
    for r0 in range(P):
        for r1 in range(P):
            for r2 in range(P):
                prod = np.ones(P, dtype=np.int64)
                for e0 in (0, 1):
                    for e1 in (0, 1):
                        for e2 in (0, 1):
                            prod = prod * f[e0][(n + e0 * r0 + e1 * r1 + e2 * r2) % P]
                rhs += int(prod.sum())
    assert lhs == rhs, (lhs, rhs)
    gmax = max(gowers_power(uvec(omega, c, rho), 3) for c in (0, 1))
    assert abs(rhs) <= gmax, (rhs, gmax)
    worst_rel = max(worst_rel, abs(rhs) / gmax if gmax else 0)
print("(3) Gowers identity with corner carries (rho=4, k=3): 12 random (omega, delta) cases, all equal; |RHS| <= max_c U^3-power,"
      " max ratio %.3f" % worst_rel)

# ---------------- (4) constants of Lemma L2Nu for small rho
c2, C2, c3, C3 = 0.0760, 1.111, 0.0419, 1.091
TT = {}


def tvec(r):
    if r not in TT:
        TT[r] = np.array([t(v) for v in range(1 << r)], dtype=np.int64)
    return TT[r]


def u2_power(f):           # ||f||_{U^2}^4 (normalised), f real of length P
    F = np.fft.fft(f) / len(f)
    return float((np.abs(F) ** 4).sum())


def u3_power(f):           # ||f||_{U^3}^8 = E_r ||f f(.+r)||_{U^2}^4
    P = len(f)
    idx = (np.arange(P)[None, :] + np.arange(P)[:, None]) % P
    D = f[None, :] * f[idx]
    F = np.fft.fft(D, axis=1) / P
    return float((np.abs(F) ** 4).sum(axis=1).mean())


res = []
for rho in range(2, 15):
    P = 1 << rho
    tv = tvec(rho)
    worst2 = 0.0
    for omega in range(P):
        A = activity(omega, rho)
        bound = C2 * 2.0 ** (-4 * c2 * A)
        for c in (0, 1):
            f = tv * tv[(np.arange(P) + omega + c) % P]
            worst2 = max(worst2, u2_power(f) / bound)
    res.append((rho, worst2))
print("(4a) max over omega,c of ||u||_{U^2}^4 / (C_2 2^{-4 c_2 A}) for rho = 2..14:",
      " ".join("%d:%.3f" % r for r in res))
res3 = []
for rho in range(2, 10):
    P = 1 << rho
    tv = tvec(rho)
    worst3 = 0.0
    for omega in range(P):
        A = activity(omega, rho)
        bound = C3 * 2.0 ** (-8 * c3 * A)
        for c in (0, 1):
            f = (tv * tv[(np.arange(P) + omega + c) % P]).astype(float)
            worst3 = max(worst3, u3_power(f) / bound)
    res3.append((rho, worst3))
print("(4b) max over omega,c of ||u||_{U^3}^8 / (C_3 2^{-8 c_3 A}) for rho = 2..9:",
      " ".join("%d:%.3f" % r for r in res3))

# ---------------- (5) (B.1): W_nu inside [(m+1)mu, lambda)
def first_good_nu(m, mmax, nu_hi=20000):
    """largest nu <= nu_hi at which nu-(m+1)mu < ceil(nu/(10(mmax+2))) (i.e. W_nu not inside), mu=floor(nu/(m+9/8))."""
    last_bad = 0
    for nu in range(1, nu_hi):
        mu = math.floor(nu / (m + 1.125))
        rho_low = nu - (m + 1) * mu
        if rho_low < math.ceil(nu / (10 * (mmax + 2))):
            last_bad = nu
    return last_bad


out = []
for mmax in (5, 11, 20, 50):
    worst = max(first_good_nu(m, mmax) for m in range(2, mmax + 1))
    out.append((mmax, worst))
print("(5) (B.1) containment: largest nu with W_nu NOT inside the window, over 2 <= m <= m_max:",
      " ".join("m_max=%d: nu<=%d" % o for o in out))
# compare with the paper's stated reason rho >= mu/8 >= nu/(10(m+2)) (rho counted with the part above nu)
ex = []
for m in (2, 5, 11):
    for nu in (40, 100, 400):
        mu = math.floor(nu / (m + 1.125))
        ex.append("m=%d nu=%d: mu/8=%.1f, nu-(m+1)mu=%d, |W_nu|(m_max=m)=%d" % (m, nu, mu / 8, nu - (m + 1) * mu,
                                                                                math.ceil(nu / (10 * (m + 2)))))
print("    examples:", "; ".join(ex))

# ---------------- (6) Beatty boxes with the carry bit
worst = 0
for it in range(20000):
    T = 1 << rng.randrange(2, 12)
    theta = rng.random() * 5
    phi = rng.random()
    G = [g for g in range(T) if math.floor(g / T + theta) == math.floor((g + 1) / T + theta - 1e-15)]
    Gx = [g for g in G if not (g / T <= 1 - phi < (g + 1) / T)
          and not any((g / T + theta <= 1 - phi + z < (g + 1) / T + theta) for z in range(-1, 8))]
    worst = max(worst, T - len(Gx))
print("(6) |[0,T) \\ G^x| over 20000 random (T, theta, phi): max", worst)
