"""Check the exact finite-character separation used in the reserve obstruction."""

from fractions import Fraction
from math import gcd


def distance(value, modulus):
    res = value % modulus
    return Fraction(min(res, modulus-res), modulus)


def main():
    tested = 0
    for first in range(2, 65):
        for second in range(2, 65):
            if first % second == 0:
                assert all(distance(u*first, second) == 0 for u in range(second))
                continue
            order = second // gcd(first, second)
            phase = max(distance(u*first, second) for u in range(second))
            assert phase == Fraction(order//2, order)
            assert phase >= Fraction(1, 3)
            tested += 1
    print(f"{tested} nondivisible ordered modulus pairs admit an exact phase at least 1/3.")


if __name__ == "__main__":
    main()
