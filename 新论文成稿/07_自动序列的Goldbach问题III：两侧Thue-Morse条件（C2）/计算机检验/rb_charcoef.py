# X1 task 29 (routeb v1.5): character coefficients of a 2-adic weight versus its Fourier masses by level.
# For F on Z/2^P and a Dirichlet character psi mod 2^P of conductor 2^f, c_psi = E_{n odd} F(n) conj(psi(n)).
# Claim (Lemma C.5): |c_psi| <= 2^{1-f/2} mu_f(F) for f >= 2, and |c_psi| <= mu_0 + mu_1 for f = 0 (psi trivial),
# where mu_j(F) = sum of |hat F(k)| over k with lev(k/2^P) = j.  Exact enough in float64 (P <= 11); margin 1e-9.
import numpy as np, itertools, random, cmath
def lev(k, P):
    if k == 0: return 0
    v = (k & -k).bit_length() - 1
    return P - v
def characters(P):
    M = 1 << P
    odd = [n for n in range(1, M, 2)]
    # discrete log: n = (-1)^a 5^b mod 2^P
    tab = {}
    x = 1
    for b in range(max(1, M >> 2)):
        tab[x % M] = (0, b); tab[(-x) % M] = (1, b); x = x * 5 % M
    chars = []
    for s in (0, 1):
        for t in range(max(1, M >> 2)):
            vals = {}
            for n in odd:
                a, b = tab[n]
                vals[n] = ((-1) ** (a * s)) * cmath.exp(2j * cmath.pi * b * t / max(1, M >> 2))
            # conductor: least f with psi(n)=1 for all n = 1 mod 2^f
            f = P
            for g in range(0, P + 1):
                if all(abs(vals[n] - 1) < 1e-9 for n in odd if n % (1 << g) == 1 % (1 << g)): f = g; break
            chars.append((f, vals))
    return chars
def check(F, P, chars):
    M = 1 << P
    Fh = np.fft.fft(np.array(F, dtype=complex)) / M      # Fh[k] = E F(n) e(-kn/M)
    mu = [0.0] * (P + 1)
    for k in range(M): mu[lev(k, P)] += abs(Fh[k])
    worst = 0.0
    for f, vals in chars:
        c = sum(F[n] * np.conj(vals[n]) for n in vals) / len(vals)
        bound = (mu[0] + mu[1]) if f == 0 else 2 ** (1 - f / 2) * mu[f]
        if f == 1: bound = mu[0] + mu[1]
        worst = max(worst, abs(c) - bound)
    return worst
random.seed(1)
for P in range(3, 10):
    chars = characters(P)
    conds = sorted(set(f for f, _ in chars))
    w = -1e9
    for trial in range(40):
        kind = trial % 3
        if kind == 0: F = [random.choice((-1, 1)) for _ in range(1 << P)]
        elif kind == 1:
            # a digit-run (borrow form) function G_{w,c} for a random window word
            wd = [random.randint(0, 1) for _ in range(P)]; c0 = random.randint(0, 1)
            F = []
            for x in range(1 << P):
                b, cnt = c0, 0
                for i in range(P):
                    nb = 1 if wd[i] - ((x >> i) & 1) - b < 0 else 0; cnt += nb; b = nb
                F.append(-1 if cnt & 1 else 1)
        else:
            th = random.randrange(1 << P)
            F = [cmath.exp(2j * cmath.pi * th * n / (1 << P)) for n in range(1 << P)]
        w = max(w, check(F, P, chars))
    print('P=%d  conductors present %s  max(|c_psi| - bound) over 40 weights = %.3e' % (P, conds, w))
