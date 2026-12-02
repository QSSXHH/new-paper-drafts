# V8, task 11: numerics for section 10 of prop_T.tex v5 (Lemma W averages, Chen P_2 inequality).
# Run: /e/Anaconda/python -I v8_p2_numerics.py > v8_p2_numerics.log
# Part A. (W-X): E over the box (d2, e1, e1') of min(1, 1/(K || c d2 e1 e1' ||)), c = b/2^M with b odd.
#         Negative control: the same average over a structured set n = d2 e1 e1' == 1 (mod 2^{M-4}).
# Part B. (W-Y): E over odd d2 ~ D of min(1, 1/(K || a d2^2 / 2^M ||)), a odd, in the Gauss range (2^M <= D^2/x^c)
#         and in the few-wraps range (2^M >= a D x^c).  Negative control: d2 restricted to d2 == 1 (mod 2^{M-5}).
# Part C. Chen's P_2 inequality with y = N^{1/3 - delta} and the extra switched term R' (three primes >= y):
#         Phi2 = f(th v) - 1/2 int_{1/v}^{1/3-delta} F((th - a) v) da/a - e^g I3/(th v) - 2 e^g I3'/(th v).
import math, random
from scipy.integrate import quad

random.seed(11)

def dist(num, M):
    r = num % (1 << M)
    return min(r, (1 << M) - r) / (1 << M)

def phi(num, M, K):
    d = dist(num, M)
    return 1.0 if d == 0 else min(1.0, 1.0 / (K * d))

print("Part A (W-X): box average of min(1, 1/(K||c n||)) over n = d2 e1 e1' (odd), c = b/2^M, as K grows")
print("   control: n restricted to the class n == n0 (mod 2^{M-4}) with b n0 == 1 (mod 2^M)  (a structured modulus set)")
Do, E, M = 64, 64, 22
b = random.randrange(1, 1 << M, 2)
n0 = pow(b, -1, 1 << M)
lo = Do * E * E
for K in (2 ** 8, 2 ** 10, 2 ** 12, 2 ** 14):
    tot = 0.0; cnt = 0
    for d2 in range(Do | 1, 2 * Do, 2):
        for e1 in range(E | 1, 2 * E, 2):
            for e2 in range(E | 1, 2 * E, 2):
                tot += phi(b * d2 * e1 * e2, M, K); cnt += 1
    ctrl = [n0 + (1 << (M - 4)) * k for k in range(4000)]
    avc = sum(phi(b * n, M, K) for n in ctrl) / len(ctrl)
    print("  Do=E=64, 2^M=2^22, K=2^%d: box average = %.2e  [scale 2^M/(K Do E^2) + 1/K = %.2e];  control = %.2e"
          % (int(math.log2(K)), tot / cnt, (1 << M) / (K * Do * E * E) + 1 / K, avc))

print("Part B (W-Y): average over odd d ~ D of min(1, 1/(K||a d^2/2^M||)), as K grows")
print("   control: d restricted to d == d0 (mod 2^{M-5}) with a d0^2 == 1 (mod 2^M)")
def sqrt_mod2(u, M):
    # u == 1 mod 8: Hensel-lift a square root of u modulo 2^M
    x = 1
    for k in range(3, M):
        if (x * x - u) % (1 << (k + 1)) != 0:
            x += 1 << (k - 1)
    assert (x * x - u) % (1 << M) == 0
    return x
for (D, M, label, abits) in [(2 ** 12, 18, "Gauss range", 18), (2 ** 12, 20, "Gauss range", 20), (2 ** 10, 30, "few-wraps range", 10)]:
    a = random.randrange(1, 1 << abits, 8) | 1
    a = a - (a % 8) + 1          # a == 1 mod 8, so that a^{-1} is a square mod 2^M
    d0 = sqrt_mod2(pow(a, -1, 1 << M) % (1 << M), M)
    for K in (2 ** 8, 2 ** 12):
        ds = list(range(D | 1, 2 * D, 2))
        avg = sum(phi(a * d * d, M, K) for d in ds) / len(ds)
        ctrl = [d0 + (1 << (M - 5)) * k for k in range(0, 4000)]
        avc = sum(phi(a * d * d, M, K) for d in ctrl) / len(ctrl)
        print("  [%s] D=2^%d 2^M=2^%d K=2^%d: average = %.2e (log K/K = %.2e);  control = %.2e"
              % (label, int(math.log2(D)), M, int(math.log2(K)), avg, math.log(K) / K, avc))

print("Part C: Chen P_2 inequality with y = N^{1/3 - delta}")
EG = math.exp(0.5772156649015329)
def F(s):
    if s <= 3:
        return 2 * EG / s
    if s <= 5:
        val, _ = quad(lambda t: 2 * EG * math.log(t - 2) / (t - 1), 3, s)
        return (2 * EG + val) / s
    raise ValueError
def f(s):
    if s <= 2:
        return 0.0
    if s <= 4:
        return 2 * EG * math.log(s - 1) / s
    if s <= 6:
        val, _ = quad(lambda t: F(t - 1), 4, s)
        return (4 * f(4) + val) / s
    raise ValueError
def I3(v, beta):
    val, _ = quad(lambda a1: math.log((1 - a1 - beta) / beta) / (1 - a1) / a1, 1 / v, beta)
    return val
def I3p(beta):
    val, _ = quad(lambda a1: math.log((1 - 2 * a1) / a1) / (1 - a1) / a1, beta, 1 / 3)
    return val
def Phi2(v, th, delta, thB=None):
    thB = th if thB is None else thB
    beta = 1 / 3 - delta
    S = f(th * v)
    half, _ = quad(lambda a: F((th - a) * v) / a, 1 / v, beta, limit=200)
    sw = EG * I3(v, beta) / (thB * v)
    sw2 = 2 * EG * I3p(beta) / (thB * v)
    return S, 0.5 * half, sw, sw2, S - 0.5 * half - sw - sw2
print("  check: I3(10, 1/3) = %.6f (classical 0.490995)" % I3(10, 1 / 3))
for th, delta, thB in ((0.5, 0.0, 0.5), (0.495, 0.005, 0.49), (0.49, 0.01, 0.48), (0.476, 0.0, 0.476)):
    best = None
    for k in range(32, 49):
        v = k / 4
        if th * v > 6 or th * v - 1 > 5 or 3 * delta >= 1 / v:
            continue
        S, half, sw, sw2, W = Phi2(v, th, delta, thB)
        if best is None or W > best[-1]:
            best = (v, S, half, sw, sw2, W)
    v, S, half, sw, sw2, W = best
    print("  thetaA=%.3f thetaB=%.3f delta=%.3f: best v=%.2f  f=%.5f  half-sum=%.5f  switch=%.5f  extra switch R'=%.6f  Phi2=%+.5f (Phi2/f=%+.4f)"
          % (th, thB, delta, v, S, half, sw, sw2, W, W / S))
