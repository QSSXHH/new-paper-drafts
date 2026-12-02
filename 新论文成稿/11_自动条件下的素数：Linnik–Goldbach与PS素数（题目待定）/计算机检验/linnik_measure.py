# linnik_measure.py -- sanity check of the lemma on the large values of G (Section 3):
# meas{|G|>=lam L} <= J exp(-L I(lam cos(pi/J))) and meas{Re G >= lam L} <= exp(-L I(lam)), G(a) = sum_{k=1}^L e(2^k a).
# Monte Carlo with exact dyadic alpha.  Evidence only.  Run: python -I linnik_measure.py > linnik_measure.log
import math, random, cmath
def I(x): return (1+x)/2*math.log(1+x) + (1-x)/2*math.log(1-x)
random.seed(3)
L = 22; B = 60          # alpha = m / 2^B, exact
n = 400000
for lam in (0.6, 0.7, 0.8):
    hitA = hitR = 0
    for _ in range(n):
        m = random.getrandbits(B)
        s = 0j
        for k in range(1, L+1):
            r = ((m << k) & ((1 << B) - 1)) / (1 << B)
            s += cmath.exp(2j*math.pi*r)
        if abs(s) >= lam*L: hitA += 1
        if s.real >= lam*L: hitR += 1
    J = 16
    print(f"L={L} lam={lam}: MC meas|G|>=lamL ~ {hitA/n:.2e}, bound J e^(-L I(lam cos pi/J)) = {J*math.exp(-L*I(lam*math.cos(math.pi/J))):.2e};"
          f"  MC meas ReG>=lamL ~ {hitR/n:.2e}, bound e^(-L I(lam)) = {math.exp(-L*I(lam)):.2e}")
