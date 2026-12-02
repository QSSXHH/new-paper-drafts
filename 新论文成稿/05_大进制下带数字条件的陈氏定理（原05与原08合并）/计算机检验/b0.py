# Task 41: b0 from alpha_b < omega/2, alpha_b = log(C_b b log b/(b-1))/log b, C_b = 1 + 3/log b (Nath Lemma 9.1 upper end).
# Solve in L = ln b (floating point; b is astronomically large, so b/(b-1) = 1 to machine precision).
import math
def alpha(L):  # ln b = L
    Cb = 1 + 3 / L
    return (math.log(Cb * L) + 0.0) / L     # log(b/(b-1)) ~ 1/b is negligible
def solve(target):
    lo, hi = 10.0, 1e9
    for _ in range(200):
        mid = (lo + hi) / 2
        if alpha(mid) < target: hi = mid
        else: lo = mid
    return hi
for delta in (1e-3, 1e-2):
    for name, omega in (("omega=delta/2 (primes: expwellfac, Omega_1)", delta / 2), ("omega=delta (switched: explin)", delta)):
        L = solve(omega / 2)
        print(f"delta={delta:g}  {name}: ln b0 = {L:.4g}, log10 b0 = {L / math.log(10):.4g}, check alpha={alpha(L):.3e} vs omega/2={omega/2:.1e}")
# lower end C_b = 1/log b (Nath's range): alpha = log(b/(b-1))/log b, tiny: shows C_b's role
L = solve(2.5e-4); print(f"(C_b at upper end 1+3/log b) dominant factor: log(C_b log b)/log b; at b0: C_b log b = {(1+3/L)*L:.4g}")
