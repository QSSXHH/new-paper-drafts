"""Exact exponent accounting for the v1.01 proof and the strict Type I chapter."""
from fractions import Fraction as F

m = F(3, 4)
tau = F(3, 8)
S = F(3, 2)
w = F(23, 16)
h = F(1)
E = max(m, tau)  # E also has a logarithmic factor.
R = tau / 2 - S
exponents = {
    "m*tau/D": m + tau - 1,
    "carry centre shift": 1 + (m + tau) / 2,
    "R*w": R + w,
    "D*sqrt(E_D)/w": 1 + E / 2 - w,
    "window fraction": 2 * (w - S),
    "point upper loss": max(F(0), tau + E - 1),
    "distinct digit pairs": 2 * (w - h) - max(F(0), tau + E - 1),
}
assert tuple(exponents.values()) == tuple(
    F(num, 16) for num in (2, 25, 2, -1, -2, 2, 12)
)
# The moderate-deviation interval contains this many compatible carry levels.
assert (m + tau) / 2 == F(9, 16)
for name, exponent in exponents.items():
    print(f"{name:24s} {exponent}")

def width(windows):
    return F(8, 9) + F(windows - 3, 4)

assert width(6) / (1 + width(6)) == F(59, 95)
theta = F(9995, 10000)
rho = theta / (1 - theta)
assert width(7995) < rho < width(7996)
assert 7996 + 2 == 7998
print("U^8 uses six windows and gives strict levels < 59/95.")
print("Strict level .9995 requires 7996 windows, hence U^7998 with the new transfer.")
