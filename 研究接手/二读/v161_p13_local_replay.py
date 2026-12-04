"""Exact carry-interval and digit support checks with composite-base units."""

from collections import defaultdict
from itertools import product
from math import gcd, lcm
from random import Random


def digits(n, q):
    word = []
    while n:
        n, digit = divmod(n, q)
        word.append(digit)
    return word


def value(word, q):
    out = 0
    for digit in reversed(word):
        out = out * q + digit
    return out


def modulus_parts(modulus, q):
    outside = modulus
    while (d := gcd(outside, q)) > 1:
        outside //= d
    inside = modulus // outside
    length = 1
    while q**length % inside:
        length += 1
    return inside, outside, length


def carry_update(target_digit, first_digit, incoming):
    return int(first_digit + incoming > target_digit)


def branch_intervals(n, q, modulus, r, strict=True):
    word = digits(n, q)
    inside, _, length = modulus_parts(modulus, q)
    intervals = []
    for prefix in range(r % inside, q**length, inside):
        residues = (prefix % q, (n - prefix) % q)
        if strict:
            usable = all(gcd(u, q) == 1 for u in residues)
        else:
            usable = all(residues)
        if not usable:
            continue
        carry, count, x = 0, 0, prefix
        for target in word[:length]:
            x, digit = divmod(x, q)
            carry = carry_update(target, digit, carry)
            count += carry
        if carry:
            unlock = next(j for j in range(length, len(word)) if word[j] > 0)
            intervals.append((count + unlock - length, count + len(word) - length - 1))
        else:
            unlock = next((j for j in range(length, len(word)) if word[j] < q - 1), len(word))
            intervals.append((count, count + max(len(word) - 1 - unlock, 0)))
    return intervals


def predicted(n, q, m1, m2, modulus, a, b, r, intervals):
    _, outside, _ = modulus_parts(modulus, q)
    g1, g2 = gcd(m1, q - 1), gcd(m2, q - 1)
    if (a + b - n) % gcd(g1, g2):
        return False
    if (r - a) % gcd(outside, g1) or (r - (n - b)) % gcd(outside, g2):
        return False
    total = sum(digits(n, q))
    m = gcd(m1, m2)
    carry_modulus = m // gcd(m, q - 1)
    return any(
        (total + (q - 1) * carry - a - b) % m == 0
        for lo, hi in intervals for carry in range(lo, min(hi + 1, lo + carry_modulus))
    )


def supported_carries(n, q, strict=True):
    current = {(0, 0)}
    for i, target in enumerate(digits(n, q)):
        upcoming = set()
        for incoming, count in current:
            for x in range(q):
                outgoing = carry_update(target, x, incoming)
                y = target + q * outgoing - incoming - x
                if i == 0:
                    if strict and (gcd(x, q) != 1 or gcd(y, q) != 1):
                        continue
                    if not strict and not (x and y):
                        continue
                upcoming.add((outgoing, count + outgoing))
        current = upcoming
    return {count for carry, count in current if carry == 0}


def count_all_classes(n, q, m1, m2, modulus):
    current = {(0, 0, 0, 0): 1}
    factor = 1 % modulus
    for i, target in enumerate(digits(n, q)):
        following = defaultdict(int)
        for (incoming, a, b, residue), count in current.items():
            for x in range(q):
                outgoing = carry_update(target, x, incoming)
                y = target + q * outgoing - incoming - x
                if i == 0 and (gcd(x, q) != 1 or gcd(y, q) != 1):
                    continue
                key = (outgoing, (a + x) % m1, (b + y) % m2, (residue + x * factor) % modulus)
                following[key] += count
        current = following
        factor = factor * q % modulus
    return {(a, b, r): count for (carry, a, b, r), count in current.items() if carry == 0}


def fixed_digits_bound(q, m1, m2, modulus):
    _, outside, length = modulus_parts(modulus, q)
    carry_modulus = gcd(m1, m2) // gcd(m1, m2, q - 1)
    order = 1
    while pow(q, order, outside) != 1 % outside:
        order += 1
    t = lcm(m1, m2, outside) - 1
    return length + 2 * carry_modulus + order**2 * (2 * t + 3) + order * t + 2


def test_carry_intervals():
    tests = 0
    for q in range(2, 13):
        for n in range(q, min(q**4, 1400), 2):
            for strict in (False, True):
                claimed = {
                    c
                    for lo, hi in branch_intervals(n, q, 1, 0, strict=strict)
                    for c in range(lo, hi + 1)
                }
                assert claimed == supported_carries(n, q, strict=strict), (n, q, strict)
                tests += 1
    print(f"strict-unit and nonzero-digit carry intervals: {tests} exact comparisons")


def test_support_and_density():
    rng = Random(161)
    count_tests = 0
    for q, m1, m2, modulus in ((2, 2, 2, 3), (4, 3, 6, 3), (6, 2, 2, 28), (6, 5, 5, 5), (8, 2, 2, 3)):
        cost = fixed_digits_bound(q, m1, m2, modulus)
        k = cost + 12
        words = [[0] * k, [q - 1] * k, [i % q for i in range(k)], [rng.randrange(q) for _ in range(k)]]
        for word, low in product(words, range(0, min(q, 5), 2)):
            word = word.copy()
            word[0] = low
            word[-1] = max(word[-1], 1)
            n = value(word, q)
            actual = count_all_classes(n, q, m1, m2, modulus)
            for r in range(modulus):
                intervals = branch_intervals(n, q, modulus, r)
                for a, b in product(range(m1), range(m2)):
                    count = actual.get((a, b, r), 0)
                    expected = predicted(n, q, m1, m2, modulus, a, b, r, intervals)
                    assert (count > 0) == expected, (q, word, a, b, r, count, intervals)
                    assert not count or count >= q ** (k - cost)
                    count_tests += 1
        print(f"base {q}, digit moduli ({m1},{m2}), progression {modulus}, {k} digits: exact support")
    print(f"support and density checked in {count_tests} individual residue cases")


def test_strict_locks():
    for k in range(2, 13):
        assert supported_carries(6**k + 4, 6) == {k}
        assert supported_carries(6 ** (k + 1) - 4, 6) == {0}
        assert supported_carries(6**k + 4, 6, strict=False) == set(range(k + 1))
        assert supported_carries(6 ** (k + 1) - 4, 6, strict=False) == set(range(k + 1))
    print("base-6 new strict-unit locks: both families checked for k=2 through 12")


if __name__ == "__main__":
    test_carry_intervals()
    test_support_and_density()
    test_strict_locks()
