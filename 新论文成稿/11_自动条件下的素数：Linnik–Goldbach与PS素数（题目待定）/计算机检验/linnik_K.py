# linnik_K.py -- the thresholds for K in the proof of Theorem 1.1 (Thue--Morse Linnik--Goldbach).
# sigma = 2.35e-4 (input (U_t)); gamma(lam) = I(lam)/log 2 > 1 - 2 sigma holds for lam > 1 - 5.6811e-5, and the proof uses
# lam = 1 - 5.681e-5.  The condition on K is K > 2 + log(R)/log(1/lam), R = (2 + |e1+e2|) c_I/(2 C0), with 2 C0 = 1.320324.
# Run: python -I linnik_K.py > linnik_K.log
import math
def I(l): return (1+l)/2*math.log(1+l) + (1-l)/2*math.log(1-l)
def lam_for(sig):
    lo, hi = 0.0, 1.0 - 1e-15
    for _ in range(300):
        mid = (lo+hi)/2
        if I(mid)/math.log(2) > 1-2*sig: hi = mid
        else: lo = mid
    return hi
sig_max = math.log2(3*math.sqrt(3)/4)/1600
print("largest admissible sigma in (U_t): log2(3 sqrt3/4)/1600 = %.6e" % sig_max)
sig = 2.35e-4
lam0 = lam_for(sig)
print(f"sigma={sig}: gamma(lam) > 1-2 sigma  iff  lam > 1 - {1-lam0:.4e}")
lam = 1 - 5.681e-5
assert lam > lam0
twoC0 = 1.320324
for cI in (10.93, 9.363):
    for fac, case in ((4, "general signs"), (2, "e1=-e2")):
        R = fac*cI/twoC0
        x = 2 + math.log(R)/(-math.log(lam))
        print(f"c_I={cI:6.3f} {case:13s}: R={R:.3f}, K > {x:.1f}  ->  smallest K = {math.floor(x)+1}")
print("K = 62000 >= 61608 and K = 49500 >= 49408:", 62000 >= 61608 and 49500 >= 49408)
