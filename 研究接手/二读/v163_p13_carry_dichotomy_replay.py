"""Replay exact weak and strict bottom support from integer splits."""
from math import gcd


def digit_sums(limit, base):
    result = [0] * limit
    for n in range(1, limit):
        result[n] = result[n // base] + n % base
    return result


def tail_bound(number, base, length, bottom):
    digit0 = number % base
    if bottom > digit0:
        pivot = next(i for i in range(1, length) if number // base**i % base)
        return range(pivot, length)
    pivot = next(
        (i for i in range(1, length) if number // base**i % base != base - 1),
        length,
    )
    return range(max(length - 1 - pivot, 0) + 1)


def support(number, length, base, sums, condition):
    expected = set()
    actual = set()
    for residue in range(base):
        if condition(residue * (number - residue), base):
            expected.update(tail_bound(number, base, length, residue))
    for x in range(1, number):
        if condition(x * (number - x), base):
            numerator = sums[x] + sums[number - x] - sums[number]
            carries, remainder = divmod(numerator, base - 1)
            assert remainder == 0
            actual.add(carries)
    assert actual == expected
    return actual


def weak(product, base):
    return product % base != 0


def strict(product, base):
    return gcd(product, base) == 1


def main():
    targets = arithmetic_pairs = 0
    for base, maximum_length in ((2, 10), (3, 6), (4, 5), (5, 5), (6, 4), (8, 3)):
        sums = digit_sums(base**maximum_length, base)
        for length in range(2, maximum_length + 1):
            least = base**(length - 1)
            for number in range(least + least % 2, base**length, 2):
                weak_counts = support(number, length, base, sums, weak)
                strict_counts = support(number, length, base, sums, strict)
                assert strict_counts <= weak_counts
                targets += 1
                arithmetic_pairs += 2 * (number - 1)
    base, exponent = 6, 5
    number = base**exponent + 4
    sums = digit_sums(number + 1, base)
    assert support(number, exponent + 1, base, sums, strict) == {exponent}
    assert support(number, exponent + 1, base, sums, weak) == set(range(exponent + 1))
    print(f"{targets:,} even targets and {arithmetic_pairs:,} integer split checks")
    print("weak and strict support differ for 6^5+4, with strict support {5}")


if __name__ == "__main__":
    main()
