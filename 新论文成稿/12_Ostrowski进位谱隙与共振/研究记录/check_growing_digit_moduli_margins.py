from fractions import Fraction as F
from collections import Counter

D, A, B, u, v, nu = map(F,(".499", ".1687", ".3322", ".001", ".4995", ".4992"))
u_1, eta, omega, level = map(F,(".3332", ".9998", ".0002", ".9998"))
type_i = [2*u_1 + F(".333"), u+v+D, 2*B-A+D+2*omega]
assert all(x < level for x in type_i)
assert eta*u_1 > F(".333") and eta*nu > D
print("Type I exponents:", ", ".join(f"{float(x):.7f}" for x in type_i))
print("Two unit full-square margins:", eta*u_1 - F(".333"), eta*nu - D)
rho = F(1000)
zeta = F(1,100)
guards = {
    "base": F(7,32)*rho - 2,
    "early low": F(7,8)*4 - 1 - 2 - 4*zeta,
    "high": F(7,16)*rho - 2 - 2*zeta,
    "last": F(7,32)*rho - 33 - 4*zeta,
    "initial shift": (F(7,32)*rho - 1 - zeta)/3,
}
assert min(guards.values()) == F(23,50)
print("Smallest nested CRT margin (units of delta):", min(guards.values()))
cells = 12_000
b, gamma = F(".332"), F(".082")
upper = 1 - b - gamma
width = (upper - b) / cells
margins = []
for j in range(cells):
    left = b + j * width
    right = left + width
    short = min(left, 1 - right)
    switched = min(F(".498"), F(".998") * short)
    margins.append(F(".999") * short - switched)
assert min(margins) > 0
print("Smallest switched full-square margin:", min(margins))
for modulus in range(2, 129):
    radius = [min(t, modulus - t) for t in range(modulus)]
    counts = Counter(max(a, b) for a in radius for b in radius)
    assert counts.pop(0) == 1
    assert all(n <= 8 * j for j, n in counts.items())
print("Fourier shells: exact counts pass for 127 moduli")
