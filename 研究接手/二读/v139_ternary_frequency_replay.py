# Exact checks for the conditional integer carrier in the ternary theorem.
from fractions import Fraction
from itertools import product
from math import isqrt


def digits(n, q, length):
    result = []
    for _ in range(length):
        n, r = divmod(n, q)
        result.append(r)
    return result


def shifted_third_digits(q, length, target, left, right, offset):
    output = []
    carry = 0
    streams = digits(target + offset, q, length), digits(left, q, length), digits(right, q, length)
    for a, x, y in zip(*streams, strict=True):
        quotient, digit = divmod(a - x - y - carry, q)
        carry = -quotient
        assert carry in (0, 1, 2)
        output.append(digit)
    return output


def adjacent_count(word):
    return sum(a * b for a, b in zip(word, word[1:]))


def carrier_check():
    cases = 0
    for q, length in ((2, 4), (3, 3), (4, 3)):
        modulus = q**length
        offsets = 0, modulus // 3, modulus - 2
        for target in (1, modulus // 3, modulus - 1, modulus + 3):
            first = [0, 0, 0]
            second = [[0] * 3 for _ in range(3)]
            for x, y in product(range(modulus), repeat=2):
                w = shifted_third_digits(q, length, target, x, y, offsets[2])
                z = (target - x - y + offsets[2]) % modulus
                assert w == digits(z, q, length)
                values = [
                    adjacent_count(digits(x + offsets[0], q, length)),
                    adjacent_count(digits(y + offsets[1], q, length)),
                    adjacent_count(w),
                ]
                for i in range(3):
                    first[i] += values[i]
                    for j in range(3):
                        second[i][j] += values[i] * values[j]
                cases += 1
            mass = modulus**2
            assert all(second[i][j] * mass == first[i] * first[j] for i in range(3) for j in range(i))
    print(f"Exact moving ternary carrier and pairwise-independent covariance: {cases} input pairs.")


def borrowing_check():
    states = 0
    for q in range(2, 13):
        for a, old, new in product(range(q), (0, 1, 2), (0, 1, 2)):
            distinct_after = 0
            for x, y in product(range(q), repeat=2):
                delta = abs((a - x - y - old) // q - (a - x - y - new) // q)
                assert delta <= 1
                distinct_after += delta
            assert distinct_after == q * abs(old - new)
            states += 1
    print(f"Borrow coupling checked exactly in {states} local configurations.")


def concrete_primes():
    primes = 16829, 36469, 42961
    assert sum(primes) == 96259
    for p, modulus, block in zip(primes, (4, 12, 20), (4, 8, 10), strict=True):
        assert all(p % d for d in range(2, isqrt(p) + 1))
        assert p % modulus == 1 and block * 4096 <= p < (block + 1) * 4096
        assert adjacent_count(digits(p, 2, 16)) == 4
    for length in range(3, 13):
        values = [adjacent_count(digits(n, 2, length)) for n in range(1 << length)]
        mean = Fraction(sum(values), len(values))
        variance = Fraction(sum(x * x for x in values), len(values)) - mean**2
        assert mean == Fraction(length - 1, 4) and variance == Fraction(5 * length - 7, 16)
    print("True prime example verified at 96259 = 16829 + 36469 + 42961, three exact adjacent-product values 4.")


if __name__ == "__main__":
    carrier_check()
    borrowing_check()
    concrete_primes()
