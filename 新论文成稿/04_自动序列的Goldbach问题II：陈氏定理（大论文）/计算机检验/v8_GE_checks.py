# Task 22, G-E: base-q identities with states (Lemma 1.1 (a),(b),(c),(e),(g),(h) of GE_states.tex), J_{Fbar} = J_F, and the
# coset reduction inequality (Lemma 3.1) on small groups. Exponents are kept as integers mod m; all integer data int64.
import itertools, math
import numpy as np
from fractions import Fraction

I64 = np.int64
rng = np.random.default_rng(22)

def Fs(f, q, l, m, L, s, Y):
    # exponent of F^{(s)}_L(Y): windows inside the word Y_{L-1}..Y_0 s (s = (s_{-1},...,s_{-r}))
    Y = Y % (q ** L)
    dig = {}
    for i in range(L):
        dig[i] = Y % q; Y //= q
    for i, d in enumerate(s, 1):
        dig[-i] = d
    r = len(s)
    e = 0
    for p in range(l - 1 - r, L):
        idx = 0
        for i in range(l):
            idx = idx * q + dig[p - i]
        e += f[idx]
    return e % m

def tau(q, l, kappa, Y):
    Y = Y % (q ** kappa)
    d = [(Y // q ** i) % q for i in range(kappa)]
    return tuple(d[kappa - 1 - i] for i in range(l - 1))  # top l-1 digits, s_{-1} first

def sval(q, s):
    v = 0
    for d in s:
        v = v * q + d
    return v

def finite_test(f, q, l, m):
    a = l - 1
    ws = list(itertools.product(range(q), repeat=a))
    def Phi(word):
        e = 0
        for k in range(len(word) - l + 1):
            idx = 0
            for d in word[k:k + l]:
                idx = idx * q + d
            e += f[idx]
        return e % m
    psi = None
    for u in ws:
        for v in ws:
            row = [(Phi(list(u) + [b] + list(v)) - Phi(list(u) + [0] + list(v))) % m for b in range(q)]
            if psi is None:
                psi = row
            elif row != psi:
                return False
    if any((psi[b] - b * psi[1]) % m for b in range(q)):
        return False
    return ((q - 1) * psi[1]) % m == 0

fails = {k: 0 for k in "abceghJ"}
tests = {k: 0 for k in "abceghJ"}
for trial in range(3000):
    q = int(rng.choice([3, 4, 5, 10])); l = int(rng.integers(1, 4)); m = int(rng.choice([2, 3, 4, 6, 9]))
    if q ** l > 1000:
        l = 2
    f = rng.integers(0, m, size=q ** l).astype(I64)
    a = l - 1
    r = int(rng.integers(0, a + 1))
    s = tuple(int(x) for x in rng.integers(0, q, size=r))
    L = int(rng.integers(l - 1 + 1, l + 6))
    Y = int(rng.integers(0, q ** (L + 2)))
    # (a)
    kappa = int(rng.integers(l - 1, L + 1))
    lhs = Fs(f, q, l, m, L, s, Y)
    rhs = (Fs(f, q, l, m, kappa, s, Y) + Fs(f, q, l, m, L - kappa, tau(q, l, kappa, Y) if a else (), Y // q ** kappa)) % m
    tests["a"] += 1; fails["a"] += int(lhs != rhs)
    # (b)
    sf = tuple(int(x) for x in rng.integers(0, q, size=a))
    k = int(rng.integers(0, q ** L))
    tests["b"] += 1
    fails["b"] += int(Fs(f, q, l, m, L, sf, k) != Fs(f, q, l, m, L + a, (), q ** a * k + sval(q, sf)))
    # (c): W rational
    if a:
        W = Fraction(int(rng.integers(0, 10 ** 6)), int(rng.integers(1, 10 ** 3)))
        kap = int(rng.integers(l - 1, l + 4))
        lhsc = sval(q, tau(q, l, kap, math.floor(W)))
        frac = (W / q ** kap) - math.floor(W / q ** kap)
        rhsc = math.floor(q ** a * frac)
        tests["c"] += 1; fails["c"] += int(lhsc != rhsc)
    # (e)
    lam = int(rng.integers(0, 5)); K = lam + l - 1 + int(rng.integers(0, 4))
    Xc = int(rng.integers(0, q ** (K + 1))); Yc = (Xc // q ** lam) * q ** lam + int(rng.integers(0, q ** lam))
    lhs = (Fs(f, q, l, m, K, s, Xc) - Fs(f, q, l, m, K, s, Yc)) % m
    rhs = (Fs(f, q, l, m, lam + l - 1, s, Xc) - Fs(f, q, l, m, lam + l - 1, s, Yc)) % m
    tests["e"] += 1; fails["e"] += int(lhs != rhs)
    # (g)
    fb = np.array([f[sval(q, tuple(q - 1 - d for d in w))] for w in itertools.product(range(q), repeat=l)], dtype=I64)
    K = int(rng.integers(l, l + 6)); n = int(rng.integers(0, q ** K))
    tests["g"] += 1; fails["g"] += int(Fs(f, q, l, m, K, (), q ** K - 1 - n) != Fs(fb, q, l, m, K, (), n))
    # (h)
    kap = max(1, a) + int(rng.integers(0, 3)); K = kap + int(rng.integers(l, l + 4))
    Z = int(rng.integers(0, q ** (K + 1))); y = int(rng.integers(0, q ** (kap + 3)))
    y0 = y % q ** kap; y1 = y // q ** kap
    lhs = Fs(f, q, l, m, K, s, q ** kap * Z + y)
    rhs = (Fs(f, q, l, m, kap, s, y0) + Fs(f, q, l, m, K - kap, tau(q, l, kap, y0) if a else (), Z + y1)) % m
    tests["h"] += 1; fails["h"] += int(lhs != rhs)
    # J_{Fbar} = J_F
    if q ** l <= 125 and trial % 3 == 0:
        J = [jj for jj in range(m) if finite_test((jj * f) % m, q, l, m)]
        Jb = [jj for jj in range(m) if finite_test((jj * fb) % m, q, l, m)]
        tests["J"] += 1; fails["J"] += int(J != Jb)
print("Lemma 1.1 identities in base q with states (random q in {3,4,5,10}, l <= 3, m in {2,3,4,6,9}, random F, states, arguments):")
names = {"a": "(a) splitting", "b": "(b) state shift", "c": "(c) reading the state", "e": "(e) carry", "g": "(g) reflection",
         "h": "(h) stripping to states", "J": "J_{Fbar} = J_F"}
for k in "abceghJ":
    print("  %-26s tests %5d  failures %d" % (names[k], tests[k], fails[k]))

# Lemma 3.1 (coset reduction) on small groups: q=3, l=2 (a=1), rho' = rho+2, k = 0, 1
print("Lemma 3.1 (coset reduction), exact sums:")
for (q, l, m, rule, rho, k) in [(3, 2, 2, lambda w: int(w == (1, 2)), 1, 0), (3, 2, 2, lambda w: int(w == (1, 2)), 2, 0),
                                (3, 2, 3, lambda w: int(w == (1, 1)), 1, 1), (2, 2, 2, lambda w: int(w == (1, 1)), 3, 1),
                                (2, 3, 2, lambda w: int(w == (1, 0, 1)), 2, 1), (4, 2, 3, lambda w: int(w == (1, 3)), 1, 0)]:
    f = np.array([rule(w) % m for w in itertools.product(range(q), repeat=l)], dtype=I64)
    a = l - 1; rp = rho + 2 * a; Gn = q ** rp; Hgen = q ** a
    vals = np.exp(2j * np.pi * np.array([Fs(f, q, l, m, rp, (), y) for y in range(Gn)]) / m)
    eps = list(itertools.product((0, 1), repeat=k + 2))
    tot = 0j
    Hs = [Hgen * t for t in range(Gn // Hgen)]
    for x in range(Gn):
        for c in range(Gn):
            for c2 in range(Gn):
                for sv in itertools.product(Hs, repeat=k):
                    pr = 1 + 0j
                    for e in eps:
                        arg = (x + e[0] * c + e[-1] * c2 + sum(e[1 + i] * sv[i] for i in range(k))) % Gn
                        v = vals[arg]
                        pr *= v if sum(e) % 2 == 0 else np.conj(v)
                    tot += pr
    # right side
    Gs = q ** (rho + a)
    best = 0.0
    for sigma in itertools.product(range(q), repeat=a):
        g = np.exp(2j * np.pi * np.array([Fs(f, q, l, m, rho + a, sigma, y) for y in range(Gs)]) / m)
        kk = k + 2
        tot2 = 0j
        for x in range(Gs):
            for hs in itertools.product(range(Gs), repeat=kk):
                pr = 1 + 0j
                for e in itertools.product((0, 1), repeat=kk):
                    v = g[(x + sum(e[i] * hs[i] for i in range(kk))) % Gs]
                    pr *= v if sum(e) % 2 == 0 else np.conj(v)
                tot2 += pr
        best = max(best, (tot2 / Gs ** (kk + 1)).real)
    rhs = Gn ** 3 * (Gn // Hgen) ** k * best
    print("  q=%d l=%d m=%d rho=%d k=%d: |LHS| = %.6g <= RHS = %.6g : %s" % (q, l, m, rho, k, abs(tot), rhs, abs(tot) <= rhs * (1 + 1e-9)))
print("Lemma 2.1 (L1_q, second form): not re-tested in base q here; the binary exact test is block_chen S2 (pattern_identities.log).")
