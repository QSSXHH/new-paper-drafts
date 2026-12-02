# v11_twf_checks2b.py -- V11: breakdown of N2 (Case A1 count) by s1, with the T2 bound |B| + K*D_X evaluated exactly. Stdlib only.
from math import isqrt

SC = 10 ** 60
PHI = (SC + isqrt(5 * SC * SC)) // 2
Do, E, E2 = 64, 32, 32
ns = [m * e * f for m in range(Do, 2 * Do) for e in range(E, 2 * E) for f in range(E2, 2 * E2)]
Qs, q0 = 2000, 8
widths = {}
for q in range(1, q0):
    for b in range(q):
        c = (b * SC) // q
        widths[c] = max(widths.get(c, 0), SC // (q * Qs))
K = len(widths)
meas = sum(2 * w for w in widths.values()) / SC


def inB(fN):
    for c, w in widths.items():
        d = abs(fN - c)
        if min(d, SC - d) <= w:
            return True
    return False


def disc_progression(cN, X, grid=2000):
    """star discrepancy of {n c}, n < X, estimated on a grid of test intervals [0, j/grid) (lower bound for D_X)."""
    cnt = [0] * (grid + 1)
    for n in range(1, X + 1):
        cnt[((n * cN) % SC) * grid // SC + 1] += 1
    acc, worst = 0, 0.0
    for j in range(1, grid + 1):
        acc += cnt[j]
        worst = max(worst, abs(acc / X - j / grid))
    return worst


X = 2 * Do * 2 * E * 2 * E2
print("|B| = %.5f, K = %d intervals, multiset size %d, X = %d" % (meas, K, len(ns), X))
for s1 in (1, 2, 3, 4, 5, 7, 8, 13, 21, 34, 55, 89):
    cN = s1 * PHI
    frac = sum(1 for n in ns if inB((n * cN) % SC)) / len(ns)
    D = disc_progression(cN, X)
    print("s1 = %2d: fraction %.5f = %.2f |B|;  ||s1 phi|| = %.4f;  D_X(s1 phi) >= %.5f;  |B| + K D_X >= %.4f" % (
        s1, frac, frac / meas, min((cN % SC), SC - (cN % SC)) / SC, D, meas + K * D))
