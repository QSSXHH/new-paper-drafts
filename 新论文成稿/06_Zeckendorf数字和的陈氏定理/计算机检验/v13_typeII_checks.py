# v13_typeII_checks.py -- exact checks for zeck_typeII.tex (V13). Integers and fractions only.
# Run: python -I v13_typeII_checks.py > v13_typeII_checks.log
import random
from fractions import Fraction
from math import gcd, floor, ceil

random.seed(20261130)

# ---------- Zeckendorf digit sum ----------
FIB = [1, 2]
while FIB[-1] < 10**13:
    FIB.append(FIB[-1] + FIB[-2])


def zsum(n):
    """Zeckendorf sum of digits of n >= 0 (greedy)."""
    assert n >= 0
    s = 0
    i = len(FIB) - 1
    while n > 0:
        while FIB[i] > n:
            i -= 1
        n -= FIB[i]
        s += 1
        i -= 2 if i >= 2 else i
    return s


def zsum_check():
    # sanity: greedy gives a valid representation; compare with a slow recursion on small n
    for n in range(0, 3000):
        # slow: z(n) = 1 + z(n - F) with F the largest Fibonacci <= n
        m, s = n, 0
        while m > 0:
            F = max(f for f in FIB if f <= m)
            m -= F
            s += 1
        assert s == zsum(n), n
    return True


# ---------- C1: reversal (Lemma rev, case R) ----------
def check_C1(trials=800):
    bad = 0
    for _ in range(trials):
        N = random.randint(10**5, 10**9)
        A = random.randint(10, 600)
        xi1 = random.randint(A, 2 * A - 1)
        xi2 = random.randint(A, 2 * A - 1)
        if xi1 == xi2:
            xi2 = xi1 + 1
        k = random.randint(1, 2000)
        L = random.randint(1, 80)
        h = random.randint(0, 1000)
        top = (N - h) // max(xi1, xi2)          # need xi_i * b_max + h <= N
        if top < k * (L - 1):
            continue
        b1 = random.randint(0, top - k * (L - 1))
        bmax = b1 + k * (L - 1)
        assert xi1 * bmax + h <= N and xi2 * bmax + h <= N
        lhs = [(zsum(N - h - xi1 * (b1 + k * n)), zsum(N - h - xi2 * (b1 + k * n))) for n in range(L)]
        bp = N - h - xi1 * bmax
        dp = N - h - xi2 * bmax
        assert bp >= 0 and dp >= 0
        rhs = [(zsum(bp + xi1 * k * n), zsum(dp + xi2 * k * n)) for n in range(L)]
        # the reversed left side must equal the right side term by term
        if lhs[::-1] != rhs:
            bad += 1
    return bad


# ---------- C2: gcd/lcm (Lemma crt) ----------
def check_C2(mmax=7):
    bad = 0
    cases = 0
    for mi in range(1, mmax + 1):
        for mip in range(1, mmax + 1):
            for mo in range(1, mmax + 1):
                n1, n2 = mi * mo, mip * mo
                g = gcd(mi, mip)
                e, ep = mi // g, mip // g
                r = g * mo
                frak = g * e * ep * mo
                Lc = n1 * n2 // gcd(n1, n2)
                assert Lc == frak
                cands = [b for b in (1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31) if gcd(b, mi * mip * mo) == 1]
                for b0 in (random.choice(cands),):
                    # bitmasks over b mod Lc
                    mask1 = []
                    for a in range(n1):
                        m = 0
                        for b in range(Lc):
                            if (a * b - b0) % n1 == 0:
                                m |= 1 << b
                        mask1.append(m)
                    mask2 = []
                    for a in range(n2):
                        m = 0
                        for b in range(Lc):
                            if (a * b - b0) % n2 == 0:
                                m |= 1 << b
                        mask2.append(m)
                    for a in range(n1):
                        for ap in range(n2):
                            cnt = bin(mask1[a] & mask2[ap]).count("1")
                            pred = 1 if (gcd(a, n1) == 1 and gcd(ap, n2) == 1 and (a - ap) % r == 0) else 0
                            cases += 1
                            if cnt != pred:
                                bad += 1
    return cases, bad


# ---------- helpers for intervals ----------
def ints_in(lo, hi, typ):
    """integers in [lo,hi) if typ=='-' or in (lo,hi] if typ=='+'; lo,hi Fractions."""
    if typ == '-':
        a, b = ceil(lo), ceil(hi) - 1
    else:
        a, b = floor(lo) + 1, floor(hi)
    return a, b  # inclusive range, possibly empty (a>b)


def count_class(lo, hi, typ, k, bstar):
    a, b = ints_in(lo, hi, typ)
    if a > b:
        return 0, None
    first = a + ((bstar - a) % k)
    if first > b:
        return 0, None
    return (b - first) // k + 1, first


# ---------- C3: exact split (Cor shortW) ----------
def check_C3(trials=20000):
    bad_count = bad_range = bad_split = 0
    for _ in range(trials):
        M = random.randint(1, 400)
        frak = random.randint(M, 8 * M - 1)
        Bp = Fraction(random.randint(16 * M, 2000 * M * 17), random.randint(1, 17))
        if Bp < 16 * M:
            Bp = Fraction(16 * M)
        lo = Fraction(random.randint(0, 10**7), random.randint(1, 50))
        typ = random.choice('+-')
        bstar = random.randint(0, frak - 1)
        n, _ = count_class(lo, lo + Bp, typ, frak, bstar)
        if n not in (floor(Bp / frak), ceil(Bp / frak)):
            bad_count += 1
        N0 = floor(Bp / (16 * M))
        if not (N0 >= 1 and 2 * N0 <= n <= 16 * N0 + 17):
            bad_range += 1
            continue
        kj = n // N0
        sj = n - kj * N0
        pieces = [N0] * (kj - 1) + [N0 + sj]
        if not (2 <= kj <= 33 and sum(pieces) == n and all(N0 <= p < 2 * N0 for p in pieces)):
            bad_split += 1
    return bad_count, bad_range, bad_split


# ---------- C4: short intervals and the cut (Lemma short) ----------
def check_C4(trials=6000):
    """B <= 4000, direct enumeration; pieces are the K half-open intervals of length B/K."""
    bad = 0
    maxratio = Fraction(0)
    for _ in range(trials):
        B = Fraction(random.randint(7, 4000 * 7), 7)
        if B < 1:
            continue
        K = random.randint(1, 40)
        Bp = B / K
        k = random.randint(1, 200)
        bstar = random.randint(0, k - 1)
        typ = random.choice('+-')
        Y = Fraction(random.randint(0, int(3 * B) + 1)) + Fraction(random.randint(0, 9), 10)
        a, b = ints_in(B, 2 * B, typ)
        total = sum(1 for t in range(a, b + 1) if (t - bstar) % k == 0 and t < Y)
        full = 0
        partial_pieces = 0
        part_count = 0
        for j in range(K):
            lo = B + j * Bp
            hi = lo + Bp
            pa, pb = ints_in(lo, hi, typ)
            if pa > pb:
                continue
            if pb < Y:  # every integer of the piece is below the cut
                n, _ = count_class(lo, hi, typ, k, bstar)
                if n not in (floor(Bp / k), ceil(Bp / k)):
                    bad += 1
                full += n
            elif pa < Y:  # partial piece
                partial_pieces += 1
                pc = sum(1 for t in range(pa, pb + 1) if t < Y and (t - bstar) % k == 0)
                part_count += pc
                if pc > Bp / k + 1:
                    bad += 1
                maxratio = max(maxratio, Fraction(pc) / (Bp / k + 1))
        if partial_pieces > 1 or full + part_count != total:
            bad += 1
    return bad, float(maxratio)


# ---------- C5: endpoints (Lemma ends) ----------
def check_C5(trials=20000):
    bad = 0
    for _ in range(trials):
        U = Fraction(random.randint(1, 10**6), random.randint(1, 1000))
        if U < 1:
            U = U + 1
        a, b = ints_in(U, 2 * U, '-')
        U1 = Fraction(ceil(U)) - Fraction(1, 2)
        a1, b1 = ints_in(U1, 2 * U1, '+')
        if a <= b and not (a1 <= a and b <= b1):
            bad += 1
        if not (U - Fraction(1, 2) <= U1 <= U + Fraction(1, 2)):
            bad += 1
        a, b = ints_in(U, 2 * U, '+')
        U2 = Fraction(floor(U) + 1)
        a2, b2 = ints_in(U2, 2 * U2, '-')
        if a <= b and not (a2 <= a and b <= b2):
            bad += 1
        if not (U < U2 <= U + 1):
            bad += 1
    return bad


# ---------- C6: diagonal and large-g counts (Lemmas diag, largeg); sizes (eq:sizes) ----------
LN2_UP = Fraction(7, 10)  # ln 2 < 0.7


def ln_up(x):
    return x.bit_length() * LN2_UP  # ln x <= bitlen * ln 2


def crt_class(a, ap, mi, mip, mo, b0):
    n1, n2 = mi * mo, mip * mo
    if gcd(a, n1) != 1 or gcd(ap, n2) != 1:
        return None
    u1 = b0 * pow(a, -1, n1) % n1
    u2 = b0 * pow(ap, -1, n2) % n2
    gg = gcd(n1, n2)
    if (u1 - u2) % gg:
        return None
    Lc = n1 * n2 // gg
    # brute CRT (small)
    for t in range(u1, Lc, n1):
        if (t - u2) % n2 == 0:
            return t, Lc
    raise AssertionError


def check_C6():
    out = []
    for (A, B, Di, Do, G) in [(64, 1 << 16, 4, 8, 2), (64, 1 << 18, 8, 8, 3), (128, 1 << 18, 4, 16, 2)]:
        x = A * B
        diag = 0
        large = 0
        for mo in range(Do, 2 * Do):
            for mi in range(Di, 2 * Di):
                for mip in range(Di, 2 * Di):
                    g = gcd(mi, mip)
                    for a in range(A, 2 * A):
                        for ap in range(A, 2 * A):
                            if a != ap and g <= G:
                                continue
                            res = crt_class(a, ap, mi, mip, mo, 1)
                            if res is None:
                                continue
                            bt, frak = res
                            # number of b in [B,2B) with b = bt mod frak
                            cnt = (2 * B - 1 - bt) // frak - (B - 1 - bt) // frak
                            if a == ap:
                                diag += cnt
                            else:
                                large += cnt
        lx = ln_up(x)
        bound_diag = 64 * A * B * lx ** 3
        bound_large = 64 * A * A * B * lx ** 2 / (G * Do) + 64 * A * B * lx ** 3
        out.append((A, B, Di, Do, G, diag, float(Fraction(diag) / bound_diag), large,
                    float(Fraction(large) / bound_large)))
    # sizes: |G| <= 32 A^2 E E'/g, |F(A,D)| <= 8A^2
    sz = []
    for (A, D) in [(50, 7), (64, 16), (100, 33)]:
        cnt = 0
        for d in range(D + 1, 2 * D + 1):
            for a1 in range(A + 1, 2 * A + 1):
                if gcd(a1, d) != 1:
                    continue
                for a2 in range(A + 1, 2 * A + 1):
                    if a2 != a1 and (a2 - a1) % d == 0:
                        cnt += 1
        sz.append(("F", A, D, cnt, float(Fraction(cnt, 8 * A * A))))
    for (g, Do, E, Ep, A) in [(1, 4, 2, 2, 40), (2, 3, 4, 2, 60), (3, 5, 2, 3, 90)]:
        cnt = 0
        for mo in range(Do, 2 * Do):
            r = g * mo
            for e in range(E, 2 * E):
                for ep in range(Ep, 2 * Ep):
                    for a in range(A, 2 * A):
                        for ap in range(A, 2 * A):
                            if a != ap and (a - ap) % r == 0:
                                cnt += 1
        sz.append(("G", g, Do, E, Ep, A, cnt, float(Fraction(cnt * g, 32 * A * A * E * Ep))))
    return out, sz


if __name__ == "__main__":
    print("v13_typeII_checks: exact checks for zeck_typeII.tex (integers/fractions only)")
    print("zsum self-check:", zsum_check(), flush=True)
    print("C1 reversal (Lemma rev, case R): violations =", check_C1(), flush=True)
    cases, bad = check_C2()
    print("C2 gcd/lcm (Lemma crt), m_i,m_i',m_o<=7: cases = %d, violations = %d" % (cases, bad), flush=True)
    print("C3 exact split (Cor shortW): bad counts/ranges/splits =", check_C3(), flush=True)
    print("C4 short intervals and cut (Lemma short): violations, max partial/(B'/k+1) =", check_C4(), flush=True)
    print("C5 endpoints (Lemma ends): violations =", check_C5(), flush=True)
    out, sz = check_C6()
    for row in out:
        print("C6 A=%d B=%d Di=%d Do=%d G=%d: diag=%d (ratio to bound %.2e), large-g=%d (ratio %.2e)" % row)
    for row in sz:
        print("C6 sizes", row)
