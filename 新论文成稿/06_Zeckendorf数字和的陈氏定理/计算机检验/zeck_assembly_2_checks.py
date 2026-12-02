# zeck_assembly_2_checks.py -- V7 task 58: exact checks for zeck_assembly_2.tex.  INTERNAL.
# Usage: python -I zeck_assembly_2_checks.py > zeck_assembly_2_checks.log
# Integers only (phi as a float only in the reference bound of C5).
#   C4  digit removal (DMS Lemma 6.15, used per form in Lemma 4.1 of the note): for X_eps = X0 + eps0 t0 + sum_j eps_j (s_j - s'_j),
#       with s_j, s'_j having no non-zero digit on the widened window [a_j - kappa, b_j + kappa), and X0 + ... outside the margin
#       sets A_{j0}, B_{j0}, the signed cube sum  sum_eps (-1)^{|eps|} (z_lambda(X_eps) - z_ell(X_eps))  vanishes.
#   C5  carry along a progression (Lemma 3.1 of the note): #{n < N : z(X+s) - z(X) != z_lam(X+s) - z_lam(X)}, X = n alpha + beta,
#       s = r alpha, against the bound r (3 (N + r) alpha phi^{2-lam} + 1).
import random
import itertools
import numpy as np

F = [0, 1]
while len(F) < 140:
    F.append(F[-1] + F[-2])


def digits(X):
    out = set()
    i = len(F) - 1
    while X > 0:
        while F[i] > X:
            i -= 1
        out.add(i)
        X -= F[i]
        i -= 2
    return out


def zsum(X, lo, hi):
    return sum(1 for i in digits(X) if lo <= i < hi)


def random_with_zero_window(rng, top, lo, hi):
    """random Zeckendorf integer < F_top with no digit in [lo, hi)."""
    ds, i = [], top - 1
    while i >= 2:
        if not (lo <= i < hi) and rng.random() < 0.4:
            ds.append(i)
            i -= 2
        else:
            i -= 1
    return sum(F[i] for i in ds)


def in_margin(X, a, b, kappa, fixed=False):
    """Margin sets of the digit-removal lemma.
    fixed=False (DMS (6.51) as stated): A_j = digits on [a-kappa, a) alternating (either phase) or all 0;
                                         B_j = digits on [b, b+kappa-3) alternating (either phase).
    fixed=True (Lemma 4.1 of the note):  A_j = digits on [a-kappa, a) all 0, or digits on [a-kappa+2, a) alternating;
                                         B_j = digits on [b+2, b+kappa-5) alternating.
    'alternating' = one of the two patterns 1010.., 0101.. (equivalently: no two consecutive zeros in a Zeckendorf string)."""
    d = digits(X)
    def bits(lo, hi):
        return [1 if i in d else 0 for i in range(lo, hi)]
    def alternating(v):
        return all(not (v[t] == 0 and v[t + 1] == 0) for t in range(len(v) - 1))
    if not fixed:
        lowm = bits(a - kappa, a); upm = bits(b, b + kappa - 3)
        inA = all(t == 0 for t in lowm) or alternating(lowm)
        inB = alternating(upm)
    else:
        inA = all(t == 0 for t in bits(a - kappa, a)) or alternating(bits(a - kappa + 2, a))
        inB = alternating(bits(b + 2, b + kappa - 5))
    return inA or inB


def C4(rng, ntest=4000, fixed=False, plant=False):
    lam, ell, kappa = 61, 30, 14
    wins = [(56, 61), (51, 56), (ell, 51)]                   # inner windows [a_j, b_j), j = 1..m; they partition [ell, lam)
    m = len(wins)
    print(f"C4{'b' if fixed else 'a'} digit removal, margins {'corrected (A_j: zero on [a-k,a) or alternating on [a-k+2,a); B_j: alternating on [b+2,b+k-5))' if fixed else 'as in DMS (6.51)'}{', planted dangerous chains' if plant == 1 else (', planted chains with one defect' if plant == 2 else '')}: m = {m} windows {wins}, kept [2,{ell}), lambda = {lam}, kappa = {kappa}")
    nexc = nok = nbad = 0
    for _ in range(ntest):
        X0 = rng.randrange(F[100], F[101])                      # large base point (DMS large-shift convention)
        if plant:                                               # plant a dangerous configuration at a random window
            a1, b1 = wins[rng.randrange(len(wins))]
            if rng.random() < 0.5:                              # upper: window top digit 1, zeros at b, b+1, chain from b+2 (or b+3)
                st = b1 + 2 + rng.randint(0, 1)
                keep = [i for i in digits(X0) if i < a1 or i > b1 + kappa + 4]
                chain = list(range(st, b1 + kappa + 3, 2))
                if plant == 2:
                    chain.remove(rng.choice(chain[1:]))
                X0 = sum(F[i] for i in set(keep) | {b1 - 1} | set(chain))
            else:                                               # lower: zeros at a-kappa, a-kappa+1, chain up to a-1 or a-2
                top = a1 - 1 - rng.randint(0, 1)
                keep = [i for i in digits(X0) if i < a1 - kappa - 1 or i > a1]
                chain = list(range(top, a1 - kappa + 1, -2))
                if plant == 2:
                    chain.remove(rng.choice(chain[1:]))
                X0 = sum(F[i] for i in set(keep) | set(chain))
        t0 = rng.randrange(0, F[90])
        s = [random_with_zero_window(rng, 90, a - kappa, b + kappa) for (a, b) in wins]
        sp = [random_with_zero_window(rng, 90, a - kappa, b + kappa) for (a, b) in wins]
        # exceptional test (6.51): rho = X0 + eps0 t0 + sum_{j != j0} eps_j (s_j - s'_j) in A_{j0} or B_{j0}
        exc = False
        for j0, (a, b) in enumerate(wins):
            for eps in itertools.product((0, 1), repeat=m):
                if eps[j0]:
                    continue
                for e0 in (0, 1):
                    r = X0 + e0 * t0 + sum(eps[j] * (s[j] - sp[j]) for j in range(m) if j != j0)
                    if in_margin(r, a, b, kappa, fixed):
                        exc = True
                        break
                if exc:
                    break
            if exc:
                break
        if exc:
            nexc += 1
            continue
        tot = 0
        for e0 in (0, 1):
            for eps in itertools.product((0, 1), repeat=m):
                Xe = X0 + e0 * t0 + sum(eps[j] * (s[j] - sp[j]) for j in range(m))
                sign = -1 if (e0 + sum(eps)) % 2 else 1
                tot += sign * (zsum(Xe, 2, lam) - zsum(Xe, 2, ell))
        if tot == 0:
            nok += 1
        else:
            nbad += 1
    print(f"    {ntest} random cubes: exceptional (6.51) {nexc}; non-exceptional {nok + nbad}, identity holds in {nok}, fails in {nbad}")


def zarr(X, lam=None):
    """Zeckendorf digit sum of an int64 array (all digits, or only those below lam)."""
    X = X.copy()
    out = np.zeros(X.shape, dtype=np.int64)
    for idx in range(90, 1, -1):
        Fi = np.int64(F[idx])
        msk = X >= Fi
        if lam is None or idx < lam:
            out += msk
        X -= Fi * msk
    return out


def C5(rng, nconf=30, N=2 ** 14):
    PHI = (1 + 5 ** 0.5) / 2
    print(f"C5  carry along a progression, N = {N}: count of n with z(X+s)-z(X) != z_lam(X+s)-z_lam(X), X = n alpha + beta, s = r alpha")
    worst = 0.0
    lines = []
    for _ in range(nconf):
        alpha = rng.randrange(2 ** 18, 2 ** 24); beta = rng.randrange(0, 2 ** 30); r = rng.randint(1, 64); lam = rng.randint(30, 48)
        n = np.arange(N, dtype=np.int64)
        X = n * alpha + beta; Y = X + r * alpha
        bad = int(((zarr(Y) - zarr(X)) != (zarr(Y, lam) - zarr(X, lam))).sum())
        bound = r * (3 * (N + r) * alpha * PHI ** (2 - lam) + 1)
        worst = max(worst, bad / bound)
        lines.append((lam, r, bad, bound))
    for (lam, r, bad, bound) in lines[:6]:
        print(f"    lambda = {lam}, r = {r}: exceptional {bad}, bound {bound:.1f}")
    print(f"    {nconf} configurations: max(count / bound) = {worst:.3f} (must be <= 1)")


if __name__ == "__main__":
    rng = random.Random(58)
    C4(rng, ntest=20000)
    C4(rng, ntest=20000, fixed=True)
    C4(rng, ntest=4000, fixed=False, plant=1)
    C4(rng, ntest=4000, fixed=True, plant=1)
    C4(rng, ntest=8000, fixed=True, plant=2)
    C5(rng)
