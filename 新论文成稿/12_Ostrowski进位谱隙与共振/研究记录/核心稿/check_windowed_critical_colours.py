"""Replay the exact rotational colour and CRT peak steps of Theorem 12.1."""

from fractions import Fraction
from math import gcd, lcm


def continued_fraction(modulus, depth):
    caps = [2, 3, 1, 2]
    for j in range(len(caps), depth):
        size = j + 1
        fifth_root = 1
        while (fifth_root + 1) ** 5 <= size:
            fifth_root += 1
        sparse = (size & (size - 1)) == 0
        caps.append(modulus * (1 + fifth_root * int(sparse)))

    denominator = [1]
    numerator = [0]
    previous_q, previous_p = 0, 1
    for cap in caps:
        next_q = cap * denominator[-1] + previous_q
        next_p = cap * numerator[-1] + previous_p
        previous_q, previous_p = denominator[-1], numerator[-1]
        denominator.append(next_q)
        numerator.append(next_p)
    return caps, denominator, numerator


def greedy_digits(n, caps, denominators):
    value = n
    digits = [0] * len(caps)
    for j in range(len(caps) - 1, -1, -1):
        digits[j], value = divmod(value, denominators[j])
    assert value == 0 and digits[0] < caps[0]
    for j, digit in enumerate(digits[1:], start=1):
        assert digit <= caps[j]
        assert digit != caps[j] or digits[j - 1] == 0
    assert sum(digit * q for digit, q in zip(digits, denominators)) == n
    return digits


def frac(x):
    return x - x.numerator // x.denominator


def replay_actual_colours():
    checked = 0
    target = 4200
    for g in (2, 3, 4, 5, 7):
        caps, q, p = continued_fraction(g, 25)
        cut = 4
        determinant = q[cut] * p[cut + 1] - q[cut + 1] * p[cut]
        assert abs(determinant) == 1

        u = (p[cut + 1] - p[cut]) * determinant
        v = (q[cut] - q[cut + 1]) * determinant
        for j in range(cut, len(caps)):
            assert (u * q[j] + v * p[j]) % g == 1

        alpha = Fraction(p[-1], q[-1])
        opposite = Fraction(p[-2], q[-2])
        for n in range(target + 1):
            r = target - n
            x = frac((n + 1) * alpha / g)
            y = frac((target + 2) * alpha / g - x)
            assert y == frac((r + 1) * alpha / g)

            for value, angle in ((n, x), (r, y)):
                digits = greedy_digits(value, caps, q)
                arithmetic_floor = (value + 1) * alpha
                bracketing_floor = (value + 1) * opposite
                lower = arithmetic_floor.numerator // arithmetic_floor.denominator
                upper = bracketing_floor.numerator // bracketing_floor.denominator
                assert lower == upper
                assert lower == sum(digit * pn for digit, pn in zip(digits, p))
                projected = g * angle
                floor_residue = projected.numerator // projected.denominator
                correction = sum(
                    digits[j] * (1 - u * q[j] - v * p[j]) for j in range(cut)
                )
                colour = (u * (value % g) + v * floor_residue + correction) % g
                assert colour == sum(digits) % g
                checked += 1
    return checked


def replay_crt():
    compatible = 0
    incompatible = 0
    peak_phases = 0
    for g in range(1, 17):
        for m in range(2, 33):
            shared = gcd(g, m)
            total = lcm(g, m)
            lifts = {(value % g, value % m): value for value in range(total)}
            assert len(lifts) == total
            for colour in range(g):
                for digit_class in range(m):
                    key = (colour, digit_class)
                    if (colour - digit_class) % shared:
                        assert key not in lifts
                        incompatible += 1
                        continue

                    lift = lifts[key]
                    assert 0 <= lift < total
                    for h in range(g):
                        # The phase is e(h * (colour - lift) / g).
                        assert (h * (colour - lift)) % g == 0
                        peak_phases += 1
                    compatible += 1
    return compatible, incompatible, peak_phases


def main():
    colours = replay_actual_colours()
    compatible, incompatible, peak_phases = replay_crt()
    print(f"{colours} actual reflected-leg quotient colours")
    print(f"{compatible} compatible and {incompatible} incompatible CRT pairs")
    print(f"{peak_phases} exact resonant phase cancellations")


if __name__ == "__main__":
    main()
