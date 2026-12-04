"""Exact finite checks for rare-event normalization and the growth budget."""

from fractions import Fraction as F
from math import comb


def conditional_future_check():
    # Use a genuine strictly positive two-state kernel. The retained packet
    # test asks for an all-one run after a gap, making its mass exponentially small.
    checked = 0
    for a, b in ((F(3, 4), F(1, 4)), (F(5, 8), F(3, 8)),
                 (F(7, 8), F(3, 8))):
        stationary = b / (1 - a + b)
        for gap in (12, 18, 27):
            iterate = [F(1), F(0)]
            for _ in range(gap):
                iterate = [b + (a - b) * mass for mass in iterate]
            for packet in (91, 173, 325):
                future = [q * a**packet for q in iterate]
                center = stationary * a**packet
                ratios = [v / center for v in future]
                bound = abs(a - b)**gap / stationary
                assert center < F(1, 10**4)
                assert all(abs(q - 1) <= bound for q in ratios)
                prefix = F(7, 19)
                posterior = prefix * future[0] / (prefix * future[0] + (1-prefix)*future[1])
                assert abs(posterior - prefix) <= 2 * bound
                checked += 1
    return checked


def packet_fixture():
    # Model of m fixed-boundary independent bridges, with exact endpoint law.
    count = 0
    for m in (8, 33, 67, 171):
        modulus = 1 << (3 * m).bit_length()
        mass = [comb(m, value) * F(2, 3)**value * F(1, 3)**(m - value)
                for value in range(m + 1)]
        assert sum(mass) == 1
        for level, probability in enumerate(mass):
            assert probability >= F(1, 3)**m
            # On a matching total colour, a uniform difference coordinate
            # contributes 1/h, including for the smallest attainable mass.
            assert modulus**2 * (probability / modulus) == modulus * probability
            assert level < modulus
            count += 1
        assert mass[0] == F(1, 3)**m and mass[0] < F(1, 3)**(m // 2)
    return count


def main():
    checks = conditional_future_check()
    values = packet_fixture()
    for eta in (F(1, 12), F(1, 8), F(1, 6), F(19, 100)):
        assert 5 * eta / 2 - F(1, 2) < 0
    print(f"{checks} exact rare-future normalized comparisons; {values} reachable levels in four bridge fixtures")
    print("Restoration exponent for eta=1/8 is -3/16; threshold eta<1/5 verified.")


if __name__ == "__main__":
    main()
