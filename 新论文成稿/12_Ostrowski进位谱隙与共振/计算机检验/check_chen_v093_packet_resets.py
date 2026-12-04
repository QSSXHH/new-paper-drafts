"""Exact continuant packet and physical-class checks for fixed moduli."""

from math import gcd, lcm


IDENTITY = ((1, 0), (0, 1))
BASE = ((0, 1), (1, 0))
MODIFIED = ((1, 1), (1, 0))


def product(left, right, modulus):
    return tuple(
        tuple(sum(left[i][k] * right[k][j] for k in range(2)) % modulus for j in range(2))
        for i in range(2)
    )


def power(matrix, exponent, modulus):
    result = IDENTITY
    for _ in range(exponent):
        result = product(matrix, result, modulus)
    return result


def order(matrix, modulus):
    result = matrix
    for exponent in range(1, modulus**4 + 1):
        if result == IDENTITY:
            return exponent
        result = product(matrix, result, modulus)
    raise AssertionError("An invertible matrix did not return to the identity")


def check():
    unit_cases = 0
    for g in range(2, 31):
        length = lcm(2, order(MODIFIED, g))
        assert power(BASE, length, g) == power(MODIFIED, length, g) == IDENTITY
        for preamble in [1, 2, 3]:
            start = power(BASE, preamble, g)
            finish = product(power(MODIFIED, length, g), start, g)
            assert finish == product(power(BASE, length, g), start, g)
            assert gcd(finish[0][0] - finish[1][0], g) == 1
        for target in range(0, 2 * g, 2):
            assert any(gcd(r * (target - r), g) == 1 for r in range(g))
            unit_cases += 1
    print(f"29 fixed moduli: exact packet resets and {unit_cases} even-target unit tests")


if __name__ == "__main__":
    check()
