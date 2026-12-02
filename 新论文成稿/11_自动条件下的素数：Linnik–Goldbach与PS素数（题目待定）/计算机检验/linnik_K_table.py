# linnik_K_table.py -- the table "The size of K" in the concluding remarks.
# gamma(lam) = I(lam)/log 2 with I(lam) = (1+lam)/2 log(1+lam) + (1-lam)/2 log(1-lam); condition gamma(lam) > 1 - 2 sigma;
# then K - 2 > log(ratio)/log(1/lam), ratio = (minor arc L^2 constant)/(main term constant).
# Run: python -I linnik_K_table.py > linnik_K_table.log
import math
def I(l):
    return (1+l)/2*math.log(1+l) + ((1-l)/2*math.log(1-l) if l < 1 else 0.0)
def gamma(l):
    return I(l)/math.log(2)
def lam_for(sigma):
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = (lo+hi)/2
        if gamma(mid) > 1-2*sigma: hi = mid
        else: lo = mid
    return hi
I2 = math.log(2) + 6.7814*1.2785   # int |S G|^2 <= I2 * N L^2  (Johnston-Trudgian sieve const, Platt-Trudgian C0R0)
main_cl = 1.3203                   # 2 C_0 : lower bound of singular series on even n
print("I2 const =", I2)
for sigma in [2.36e-4, 1e-3, 1e-2, 0.05, 0.1, 0.2, 0.25]:
    lam = lam_for(sigma)
    for name, dens in [("TMxTM (1/4)", 0.25), ("general mu_a mu_b=1/16", 1/16), ("mu=1/100", 1e-4)]:
        ratio = I2/(main_cl*dens)
        K = 2 + math.ceil(math.log(ratio)/math.log(1/lam))
        print(f"sigma={sigma:.2e} lam={lam:.8f} gamma={gamma(lam):.6f} {name:24s} ratio={ratio:8.2f} K>={K}")
