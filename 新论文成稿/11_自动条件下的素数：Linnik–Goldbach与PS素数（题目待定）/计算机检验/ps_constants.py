# ps_constants.py -- numerical checks of the elementary constants of the Piatetski-Shapiro part (Lemmas on aligned blocks,
# the uniform Gelfond bound, Rudin--Shapiro, and the exponent inequality in the van der Corput lemma with a phase).
# Sanity checks only.  Run: python -I ps_constants.py > ps_constants.log
import math, cmath, random

def t(n): return -1 if bin(n).count('1') % 2 else 1
def r(n):
    b = bin(n)[2:]
    return -1 if sum(1 for i in range(len(b) - 1) if b[i] == '1' and b[i+1] == '1') % 2 else 1
def e(x): return cmath.exp(2j * math.pi * x)

ok = True
# TM pair bound
c = 16 / (3 * math.sqrt(3)); print("16/(3sqrt3) =", c, "log2 =", math.log2(c), "< 1.6227:", math.log2(c) < 1.6227)
ok &= math.log2(c) < 1.6227
m = max(abs(1 - e(y)) * abs(1 - e(2 * y)) for y in [i / 200000 for i in range(200000)])
print("max |1-e(y)||1-e(2y)| on grid =", m, "<= 16/(3sqrt3):", m <= c + 1e-9); ok &= m <= c + 1e-9
K = 4 * 2**0.8114 / (2**0.8114 - 1); print("TM interval constant =", K, "<= 10:", K <= 10); ok &= K <= 10
K2 = 4 / (math.sqrt(2) - 1); print("RS interval constant =", K2, "<= 10:", K2 <= 10); ok &= K2 <= 10

# RS identities
for k in range(1, 12):
    for m_ in range(0, 40):
        for u in range(0, 2**k, max(1, 2**k // 64)):
            lhs = r(m_ * 2**k + u)
            rhs = r(m_) * r(u) * (-1 if (m_ & 1) and ((u >> (k - 1)) & 1) else 1)
            if lhs != rhs: ok = False; print("RS identity fails", k, m_, u)
random.seed(1)
for k in range(1, 13):
    for _ in range(20):
        th = random.random()
        P = sum(r(u) * e(u * th) for u in range(2**k))
        Q = sum(r(u) * (-1 if (u >> (k - 1)) & 1 else 1) * e(u * th) for u in range(2**k))
        if abs(abs(P)**2 + abs(Q)**2 - 2**(k + 1)) > 1e-6 * 2**k: ok = False; print("RS parallelogram fails", k)
print("RS identities checked")

# TM and general Gelfond interval bounds, random intervals
def worst(f, Y, trials=40, grid=400):
    w = 0
    for _ in range(trials):
        X = random.randrange(0, 10**6)
        vals = [f(n) for n in range(X, X + Y)]
        for j in range(grid):
            th = random.random()
            s = abs(sum(v * e(th * n) for n, v in zip(range(X, X + Y), vals)))
            w = max(w, s)
    return w
for Y in [16, 100, 500]:
    wt = worst(t, Y, trials=10, grid=100); wr = worst(r, Y, trials=10, grid=100)
    print(f"Y={Y}: TM max {wt:.2f} <= 10Y^0.82={10*Y**0.82:.1f}: {wt <= 10*Y**0.82};  RS max {wr:.2f} <= 10Y^0.5={10*Y**0.5:.1f}: {wr <= 10*Y**0.5}")
    ok &= wt <= 10 * Y**0.82 and wr <= 10 * Y**0.5

# shift-size exponent in the van der Corput lemma with a phase: 1/32 + 5J/C0 - (J+1) <= -(C0-6) for J+1 = C0 j
for eps in [0.25, 0.1, 0.04, 0.01]:
    C0 = math.ceil(400 / eps)
    for j in range(1, int(3 / eps) + 2):
        J = C0 * j - 1
        if 1/32 + 5*J/C0 - (J+1) > -(C0-6): ok = False; print("exponent check fails", eps, j)
    if eps * (C0 - 6) < 394: ok = False; print("eps(C0-6) < 394 at", eps)
print("exponent checks (van der Corput lemma with a phase) done")
print("ALL OK" if ok else "SOME CHECK FAILED")
