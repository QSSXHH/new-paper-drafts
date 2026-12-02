# v13_chen_numerics.py -- small-range numerics for zeck_chen.tex (V13). Integers / rationals only.
# Counts, for even N <= 10^6:
#   C(N)        = #{p < N : N-p in P_2}                       (P_2 = {n >= 2 : Omega(n) <= 2})
#   C_a(N; m)   = #{p < N : N-p in P_2, z(N-p) = a mod m}     (digit condition on the almost prime)
#   C'_a(N; m)  = #{p < N : N-p in P_2, z(p)   = a mod m}     (digit condition on the prime)
# and for twins up to X: T = #{p <= X : p+2 in P_2}, T_a (z(p+2)), T'_a (z(p)).
# Reports m*C_a/C (should be close to 1) as exact fractions printed with integer arithmetic,
# and C(N) log^2 N / (S(N) N) as a rational interval (S the Goldbach singular series).
# Run: python -I v13_chen_numerics.py > v13_chen_numerics.log
from fractions import Fraction
from math import isqrt

NMAX = 10**6 + 4


def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for p in range(2, isqrt(n) + 1):
        if s[p]:
            s[p * p::p] = bytearray(len(range(p * p, n + 1, p)))
    return s


ISP = primes_upto(NMAX)
PRIMES = [i for i in range(NMAX + 1) if ISP[i]]

# Omega(n) for n <= NMAX: add 1 for every prime power dividing n
OMEGA = bytearray(NMAX + 1)
for p in PRIMES:
    pk = p
    while pk <= NMAX:
        for k in range(pk, NMAX + 1, pk):
            OMEGA[k] += 1
        pk *= p

# Zeckendorf digit sum z(n): z(n) = 1 + z(n - F), F the largest Fibonacci number <= n (F_2=1, F_3=2, ...)
Z = bytearray(NMAX + 1)
fibs = [1, 2]
while fibs[-1] <= NMAX:
    fibs.append(fibs[-1] + fibs[-2])
j = 0
for n in range(1, NMAX + 1):
    while j + 1 < len(fibs) and fibs[j + 1] <= n:
        j += 1
    Z[n] = 1 + Z[n - fibs[j]]


def zcheck():
    # greedy representation check for a few n: digits non-adjacent and sum back to n
    for n in (1, 2, 3, 4, 12, 100, 999999, 10**6):
        m, idx, s, last = n, len(fibs) - 1, 0, None
        while m:
            while fibs[idx] > m:
                idx -= 1
            assert last is None or last - idx >= 2
            last = idx
            m -= fibs[idx]
            s += 1
        assert s == Z[n], n
    return True


def isP2(n):
    return n >= 2 and OMEGA[n] <= 2


def fmt(fr, digits=4):
    """print a non-negative Fraction with integer arithmetic"""
    scale = 10 ** digits
    v = (fr.numerator * scale) // fr.denominator
    return "%d.%0*d" % (v // scale, digits, v % scale)


# ---- rational interval for ln ----
def ln_interval(x, terms=40):
    """[lo, hi] with lo <= ln(x) <= hi for a positive Fraction/int x >= 1, via ln x = k ln2 + 2 atanh(s)."""
    x = Fraction(x)

    def atanh2(s):  # 2*atanh(s), s in [0, 1/3]
        tot = Fraction(0)
        pw = s
        for jj in range(terms):
            tot += 2 * pw / (2 * jj + 1)
            pw *= s * s
        err = 2 * pw / ((2 * terms + 1) * (1 - s * s))  # tail bound
        return tot, tot + err

    l2lo, l2hi = atanh2(Fraction(1, 3))
    k = 0
    while x >= 2:
        x /= 2
        k += 1
    s = (x - 1) / (x + 1)
    lo, hi = atanh2(s)
    return k * l2lo + lo, k * l2hi + hi


# ---- C_2 and S(N) as intervals (fixed point with directed rounding) ----
SC = 10**30
PC = 20000


def c2_interval():
    lo = hi = SC
    for p in PRIMES:
        if p < 3:
            continue
        if p >= PC:
            break
        num, den = (p - 1) ** 2 - 1, (p - 1) ** 2
        hi = -((-hi * num) // den)  # round up
        lo = (lo * num) // den      # round down
    # tail: prod_{p>=PC} (1 - 1/(p-1)^2) >= 1 - sum_{n>=PC-1} 1/n^2 >= 1 - 1/(PC-2)
    lo = (lo * (PC - 3)) // (PC - 2)
    return Fraction(lo, SC), Fraction(hi, SC)


C2LO, C2HI = c2_interval()


def sing(N):
    """Goldbach singular series 2 C_2 prod_{p | N, p > 2} (p-1)/(p-2), as an interval."""
    f = Fraction(1)
    n = N
    for p in PRIMES:
        if p * p > n:
            break
        if n % p == 0:
            if p > 2:
                f *= Fraction(p - 1, p - 2)
            while n % p == 0:
                n //= p
    if n > 2:
        f *= Fraction(n - 1, n - 2)
    return 2 * C2LO * f, 2 * C2HI * f


MS = (2, 3, 4, 5, 7)


def goldbach_counts(N):
    C = 0
    Ca = {m: [0] * m for m in MS}
    Cp = {m: [0] * m for m in MS}
    for p in PRIMES:
        if p >= N:
            break
        n = N - p
        if isP2(n):
            C += 1
            zn, zp = Z[n], Z[p]
            for m in MS:
                Ca[m][zn % m] += 1
                Cp[m][zp % m] += 1
    return C, Ca, Cp


def twin_counts(X):
    T = 0
    Ta = {m: [0] * m for m in MS}
    Tp = {m: [0] * m for m in MS}
    for p in PRIMES:
        if p > X:
            break
        if isP2(p + 2):
            T += 1
            for m in MS:
                Ta[m][Z[p + 2] % m] += 1
                Tp[m][Z[p] % m] += 1
    return T, Ta, Tp


def dev_line(tag, total, counts):
    out = []
    worst = Fraction(0)
    for m in MS:
        rs = [Fraction(m * c, total) for c in counts[m]]
        lo, hi = min(rs), max(rs)
        worst = max(worst, abs(lo - 1), abs(hi - 1))
        out.append("m=%d: m*C_a/C in [%s, %s]" % (m, fmt(lo, 3), fmt(hi, 3)))
    return "%s  %s" % (tag, "; ".join(out)), worst


if __name__ == "__main__":
    print("v13_chen_numerics (integers/rationals only); NMAX =", NMAX, flush=True)
    print("z self-check:", zcheck(), "  C_2 in [%s, %s]" % (fmt(C2LO, 8), fmt(C2HI, 8)), flush=True)
    Ns = [10**5, 2 * 10**5, 3 * 10**5, 4 * 10**5, 5 * 10**5, 6 * 10**5, 7 * 10**5, 8 * 10**5, 9 * 10**5, 10**6,
          999998, 510510, 570570, 2**19, 2 * 499979, 30030 * 32]
    seen = set()
    worst_all = Fraction(0)
    for N in Ns:
        if N in seen or N % 2 or N > NMAX - 4:
            continue
        seen.add(N)
        C, Ca, Cp = goldbach_counts(N)
        lnlo, lnhi = ln_interval(N)
        slo, shi = sing(N)
        # C log^2 N / (S(N) N) as an interval
        rlo = Fraction(C) * lnlo * lnlo / (shi * N)
        rhi = Fraction(C) * lnhi * lnhi / (slo * N)
        print("N=%d  C(N)=%d  C log^2N/(S(N)N) in [%s, %s]" % (N, C, fmt(rlo, 4), fmt(rhi, 4)), flush=True)
        line, w1 = dev_line("   z(N-p):", C, Ca)
        print(line, flush=True)
        line, w2 = dev_line("   z(p):  ", C, Cp)
        print(line, flush=True)
        worst_all = max(worst_all, w1, w2)
    X = 10**6
    T, Ta, Tp = twin_counts(X)
    lnlo, lnhi = ln_interval(X)
    rlo = Fraction(T) * lnlo * lnlo / (2 * C2HI * X)
    rhi = Fraction(T) * lnhi * lnhi / (2 * C2LO * X)
    print("twins X=%d  T=%d  T log^2X/(2C_2 X) in [%s, %s]" % (X, T, fmt(rlo, 4), fmt(rhi, 4)), flush=True)
    line, w3 = dev_line("   z(p+2):", T, Ta)
    print(line, flush=True)
    line, w4 = dev_line("   z(p):  ", T, Tp)
    print(line, flush=True)
    worst_all = max(worst_all, w3, w4)
    print("largest |m*C_a/C - 1| over all N, m, a and the four versions:", fmt(worst_all, 4), flush=True)
    print("For comparison: the sieve lower bound of zeck_chen is (Phi_2 v e^{-gamma}/m) S(N) N/log^2 N with "
          "Phi_2 v e^{-gamma} = 0.0494*10.5*0.5615 ~ 0.29 (EA numerics), i.e. 0.29 on the scale of the second column.",
          flush=True)

    # ---- independence test: (C_a/C) / rho_a, with rho_a the frequency of z = a mod m on the same range ----
    # rho^odd_a(N): among odd n < N (N-p and p+2 are odd); rho^pr_a(N): among primes p < N.
    thresholds = sorted(set([N for N in seen] + [X + 3, X + 1]))
    ref_odd, ref_pr = {}, {}
    cnt_odd = {m: [0] * m for m in MS}
    cnt_pr = {m: [0] * m for m in MS}
    n_odd = n_pr = 0
    ti = 0
    for n in range(1, NMAX + 1):
        while ti < len(thresholds) and thresholds[ti] == n:
            ref_odd[n] = (n_odd, {m: list(cnt_odd[m]) for m in MS})
            ref_pr[n] = (n_pr, {m: list(cnt_pr[m]) for m in MS})
            ti += 1
        if n & 1:
            n_odd += 1
            for m in MS:
                cnt_odd[m][Z[n] % m] += 1
        if ISP[n]:
            n_pr += 1
            for m in MS:
                cnt_pr[m][Z[n] % m] += 1

    def indep_line(tag, total, counts, ref):
        tot_ref, cref = ref
        out = []
        worst = Fraction(0)
        for m in MS:
            rs = [Fraction(counts[m][r] * tot_ref, total * cref[m][r]) for r in range(m) if cref[m][r] > 0]
            lo, hi = min(rs), max(rs)
            worst = max(worst, abs(lo - 1), abs(hi - 1))
            out.append("m=%d: [%s, %s]" % (m, fmt(lo, 3), fmt(hi, 3)))
        return "%s (C_a/C)/rho_a  %s" % (tag, "; ".join(out)), worst

    print("--- independence test: (C_a/C)/rho_a, rho_a = frequency of z = a (mod m) on odd n < N, resp. on primes < N ---",
          flush=True)
    worst_ind = Fraction(0)
    worst_m = {m: Fraction(0) for m in MS}
    for N in sorted(seen):
        C, Ca, Cp = goldbach_counts(N)
        l1, w1 = indep_line("N=%d z(N-p):" % N, C, Ca, ref_odd[N])
        l2, w2 = indep_line("N=%d z(p):  " % N, C, Cp, ref_pr[N])
        print(l1, flush=True)
        print(l2, flush=True)
        worst_ind = max(worst_ind, w1, w2)
    T, Ta, Tp = twin_counts(X)
    l3, w3 = indep_line("twins z(p+2):", T, Ta, ref_odd[X + 3])
    l4, w4 = indep_line("twins z(p):  ", T, Tp, ref_pr[X + 1])
    print(l3, flush=True)
    print(l4, flush=True)
    worst_ind = max(worst_ind, w3, w4)
    print("largest |(C_a/C)/rho_a - 1| over all cases:", fmt(worst_ind, 4), flush=True)
    # spread of z itself on [1, 10^6): mean and variance as exact rationals
    s1 = sum(Z[n] for n in range(1, 10**6))
    s2 = sum(Z[n] * Z[n] for n in range(1, 10**6))
    cnt = 10**6 - 1
    mean = Fraction(s1, cnt)
    var = Fraction(s2, cnt) - mean * mean
    print("z on [1,10^6): mean = %s, variance = %s" % (fmt(mean, 3), fmt(var, 3)), flush=True)
