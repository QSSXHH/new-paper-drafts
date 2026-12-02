# v11_twf_checks.py -- V11 task 3: small exact checks for zeck_Twf.tex. Standard library only.
# phi is represented by a rational with 80 correct digits (integer arithmetic); errors are far below the tested scales.
#  W1  Lemma T2: theta = s*phi + eps, |eps| <= 1/(6 Q^2 S), P >= 6 Q^2 S  =>  Dirichlet's q (least q<=P with ||q theta||<1/P) is >= Q.
#  W2  Why the d-progression argument of B2 fails for large moduli: for u = F_k (u >> A) the points {a u phi}, a < A,
#      lie within A/u of 0, while over the multiset n = m e e' the points {n * small * phi} equidistribute.
import random
from fractions import Fraction
from math import isqrt

SCALE = 10 ** 80
SQ5 = isqrt(5 * SCALE * SCALE)
PHI = Fraction(SCALE + SQ5, 2 * SCALE)          # (1+sqrt5)/2 to ~80 digits


def dist_int(x):
    f = x - (x.numerator // x.denominator)
    return min(f, 1 - f)


def W1(rng, trials=400):
    bad = 0
    worst = None
    for _ in range(trials):
        S = rng.randint(1, 30)
        s = rng.choice([-1, 1]) * rng.randint(1, S)
        Q = rng.randint(2, 25)
        bound = Fraction(1, 6 * Q * Q * S)
        eps = bound * Fraction(rng.randint(-1000, 1000), 1000)
        P = 6 * Q * Q * S * rng.randint(1, 3)
        theta = s * PHI + eps
        q = next(q for q in range(1, P + 1) if dist_int(q * theta) < Fraction(1, P))
        if q < Q:
            bad += 1
        worst = q if worst is None else min(worst, q / Q)
    print("W1 Lemma T2: %d trials, violations %d (Dirichlet q < Q); min q/Q = %.3f" % (trials, bad, worst))


def W2(rng):
    F = [0, 1]
    while len(F) < 60:
        F.append(F[-1] + F[-2])
    A = 400
    for k in (30, 40, 50):
        u = F[k]
        pts = [float(dist_int(a * u * PHI)) for a in range(A, 2 * A)]
        print("W2 u=F_%d (~%.1e), a in [A,2A), A=%d: max ||a u phi|| = %.2e  (all points within A/u of 0: %s)" % (
            k, u, A, max(pts), max(pts) <= 2 * A / u))
    # multiset n = m e e' with m ~ 200, e ~ 10, e' ~ 10, coefficient 3*phi (small multiplier): fraction in [0,0.1)
    cnt = tot = 0
    for m in range(200, 400):
        for e in range(10, 20):
            for e2 in range(10, 20):
                n = m * e * e2
                f = float((n * 3 * PHI) - (n * 3 * PHI).numerator // (n * 3 * PHI).denominator)
                tot += 1
                cnt += f < 0.1
    print("W2 multiset n=m e e' (m in [200,400), e,e' in [10,20)), {3 n phi} in [0,0.1): fraction %.4f (uniform: 0.1000)" % (cnt / tot))


if __name__ == "__main__":
    rng = random.Random(3)
    W1(rng)
    W2(rng)
