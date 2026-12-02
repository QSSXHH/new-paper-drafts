# v11_twf_checks2.py -- V11 task 4: checks for zeck_Twf v0.2 at proportions M/A >= 100.  Standard library only.
# Reals of the form s*phi + eps are stored as integers over SC = 10^60 (phi rounded down; error < 1 unit). Fractional parts of
# n*theta are exact up to n/SC <= 1e-50 (interval bound reported); exponential sums use double precision cos/sin of these exact
# fractional parts (error <= 1e-15 per term).
#  N1  Lemma T2, adversarial: s = Fibonacci numbers (s*phi closest to an integer), eps = -/+ 1/(6Q^2S) pushing towards that integer;
#      the least q <= P with ||q theta|| < 1/P (a convergent denominator) must be >= Q.  Control: eps = 10x and 100x the bound.
#  N2  Case A1 count on a multiset n = m e e' with M/A = 256: weighted fraction of n with {n c1} in B (q < 8, width 1/Q*)
#      against |B|, for c1 = s1*phi + eps1, s1 Fibonacci / small, eps1 tiny.  Also the Prop L non-locked count ||a n h phi|| < 1/T.
#  N3  Lemma T4 sums  E_{m,e,e'} e(beta m^2 e e')  for beta = v (s2 phi + eps2) (Case B1 / Prop L locked) and beta = v eps2 (Case B4).
import math
import random
from math import isqrt

SC = 10 ** 60
PHI = (SC + isqrt(5 * SC * SC)) // 2          # floor(phi * SC) up to 1


def frac(xN):
    return xN % SC                               # in [0, SC)


def dist(xN):
    f = xN % SC
    return min(f, SC - f)


def convergent_denominators(num, den, kmax=200):
    """denominators of the convergents of num/den (exact rational)."""
    qs = []
    q0, q1 = 0, 1
    a, b = num, den
    for _ in range(kmax):
        if b == 0:
            break
        t = a // b
        q0, q1 = q1, t * q1 + q0
        qs.append(q1)
        a, b = b, a - t * b
    return qs


def N1(rng):
    F = [1, 2]
    while F[-1] < 200:
        F.append(F[-1] + F[-2])
    res = {1: [0, 0], 10: [0, 0], 100: [0, 0]}
    for factor in (1, 10, 100):
        for S in range(1, 120):
            for s in [f for f in F if f <= S] + [rng.randint(1, S)]:
                for Q in (2, 3, 5, 8, 13, 21, 34):
                    sphiN = s * PHI
                    toward = -1 if (sphiN % SC) < SC // 2 else 1   # push towards the nearest integer of s*phi
                    epsN = toward * factor * SC // (6 * Q * Q * S)
                    thN = sphiN + epsN
                    P = 6 * Q * Q * S
                    qmin = None
                    for q in convergent_denominators(thN, SC):
                        if q > P:
                            break
                        if dist(q * thN) * P < SC:
                            qmin = q
                            break
                    res[factor][0] += 1
                    if qmin is not None and qmin < Q:
                        res[factor][1] += 1
    for factor in (1, 10, 100):
        print("N1 T2 adversarial, |eps| = %3d x 1/(6Q^2S): %d cases, Dirichlet q < Q in %d" % (factor, res[factor][0], res[factor][1]))


def N2(rng):
    Do, E, E2, A = 64, 32, 32, 256
    ns = [m * e * f for m in range(Do, 2 * Do) for e in range(E, 2 * E) for f in range(E2, 2 * E2)]
    M = Do * E * E2
    print("N2 multiset n = m e e': m in [%d,%d), e,e' in [%d,%d); M = %d, A = %d, M/A = %d, #n = %d" % (
        Do, 2 * Do, E, 2 * E, M, A, M // A, len(ns)))
    Qs = 2000
    q0 = 8
    centres = sorted({(b * SC) // q for q in range(1, q0) for b in range(q)})
    widths = {}
    for q in range(1, q0):
        for b in range(q):
            c = (b * SC) // q
            widths[c] = max(widths.get(c, 0), SC // (q * Qs))
    meas = sum(2 * w for w in widths.values()) / SC

    def inB(fN):
        for c, w in widths.items():
            d = abs(fN - c)
            d = min(d, SC - d)
            if d <= w:
                return True
        return False
    worst = 0.0
    F = [1, 2, 3, 5, 8, 13, 21, 34, 55, 89]
    for s1 in F + [4, 7, 10]:
        for epsN in (0, SC // 10 ** 6, -SC // 10 ** 6, SC // 10 ** 9):
            cN = s1 * PHI + epsN
            cnt = sum(1 for n in ns if inB((n * cN) % SC))
            ratio = (cnt / len(ns)) / meas
            worst = max(worst, ratio)
    print("    Case A1 count: |B| = %.5f (q < %d, Q* = %d); max over 52 choices of c1 of fraction/|B| = %.3f" % (meas, q0, Qs, worst))
    # Prop L non-locked: pairs (a, n), a in [A,2A), fraction with ||a n h phi|| < 1/T, h in {1,2,3}, T = 64; sample 3000 n
    T = 64
    sample = rng.sample(ns, 3000)
    worstL = 0.0
    for h in (1, 2, 3):
        cnt = tot = 0
        for n in sample:
            base = n * h * PHI
            for a in range(A, 2 * A):
                tot += 1
                cnt += dist(a * base) * T < SC
        worstL = max(worstL, (cnt / tot) / (2 / T))
    print("    Prop L non-locked: fraction of (a,n) with ||a n h phi|| < 1/T, divided by 2/T: max %.3f (T = %d, 768000 pairs per h)" % (worstL, T))
    # contrast: one progression in a with a large multiplier u = F_k, as in B2's argument
    Fk = [1, 1]
    while len(Fk) < 40:
        Fk.append(Fk[-1] + Fk[-2])
    u = Fk[32]
    cnt = sum(1 for a in range(A, 2 * A) if dist(a * u * PHI) * T < SC)
    print("    contrast: single progression a*u*phi with u = F_32 = %d >> A: fraction with ||.|| < 1/T = %.3f (expected 2/T = %.3f)" % (
        u, cnt / A, 2 / T))


def N3(rng):
    Do, E, E2 = 200, 8, 8
    terms = [(m * m * e * f) for m in range(Do, 2 * Do) for e in range(E, 2 * E) for f in range(E2, 2 * E2)]
    nterm = len(terms)

    def S(betaN):
        re = im = 0.0
        for t in terms:
            fr = (t * betaN) % SC
            ang = 2 * math.pi * (fr / SC)
            re += math.cos(ang)
            im += math.sin(ang)
        return math.hypot(re, im) / nterm
    print("N3 T4 sums over m in [%d,%d), e,e' in [%d,%d) (%d terms); 1/sqrt(D_o) = %.3f" % (Do, 2 * Do, E, 2 * E, nterm, 1 / math.sqrt(Do)))
    worst = 0.0
    for s2 in (1, 2, 3, 5, 8, 13):
        for epsN in (0, SC // 10 ** 8, -SC // 10 ** 8):
            for v in range(1, 25):
                worst = max(worst, S(v * (s2 * PHI + epsN)))
    print("    Case B1 / Prop L(ii): beta = v (s2 phi + eps2), s2 in {1,2,3,5,8,13}, |eps2| <= 1e-8, v <= 24: max |E| = %.4f" % worst)
    worst4 = 0.0
    for epsN in (SC // 10 ** 5, SC // 10 ** 6, SC // (3 * 10 ** 6)):
        sigma0 = (Do * Do * E * E2) * epsN / SC
        for v in range(1, 25):
            worst4 = max(worst4, S(v * epsN))
    print("    Case B4: beta = v eps2 (pure tiny real), sigma0 = D_o^2 E E' |eps2| in [%.0f, %.0f]: max |E| = %.4f" % (
        Do * Do * E * E2 / (3 * 10 ** 6), Do * Do * E * E2 / 10 ** 5, worst4))
    print("    interval bound on the fractional parts: |error| <= %.1e per term" % (max(terms) * 24 * 13 / SC))


if __name__ == "__main__":
    rng = random.Random(44)
    N1(rng)
    N2(rng)
    N3(rng)
