"""Finite unit-CRT and positive-denominator checks for core Chapter 7."""
from fractions import Fraction
from math import gcd, lcm

checked = compatible = 0
for o in range(1, 9):
    for e0 in range(1, 9):
        for e1 in range(1, 9):
            d0, d1 = o * e0, o * e1
            g = gcd(e0, e1)
            v = o * lcm(e0, e1)
            assert gcd(d0, d1) == o * g and lcm(d0, d1) == v
            for N in (1, 2, 3, 5, 7):
                if gcd(N, v) != 1:
                    continue
                for m0 in range(1, 13):
                    if gcd(m0, d0) != 1:
                        continue
                    a0 = N * pow(m0, -1, d0) % d0
                    for m1 in range(1, 13):
                        if gcd(m1, d1) != 1:
                            continue
                        a1 = N * pow(m1, -1, d1) % d1
                        common = o * g
                        joins = (a0 - a1) % common == 0
                        assert joins == ((m1 - m0) % common == 0)
                        checked += 1
                        if joins:
                            c0, c1 = d0 // common, d1 // common
                            shift = ((a1 - a0) // common) * pow(c0, -1, c1) % c1
                            r = (a0 + d0 * shift) % v
                            assert gcd(r, v) == 1
                            assert (r * m0 - N) % d0 == (r * m1 - N) % d1 == 0
                            W = (e0 // g) * (e1 // g) * ((m1 - m0) // common)
                            assert v * (m1 - m0) == common**2 * W
                            compatible += 1

for M, R, J, Q0, E, G in (
    (144, 32768, 7, 8, 16, 2),
    (441, 2**31, 3, 9, 64, 4),
    (24, 2**18, 3, 2, 8, 8),
):
    Q_G, E_G = Q0 * G, Fraction(E, G)
    U_G, K_G = Fraction(M, J * Q_G), Fraction(R * G, Q0 * E**2)
    L_G = Q_G * E_G**2 * M * U_G
    assert J * Q0 * R * L_G * K_G == Fraction((R * M)**2, G)

assert (checked, compatible) == (55738, 27654)
print(f"{checked} unit CRT checks, {compatible} compatible carriers, 3 exact denominators")
