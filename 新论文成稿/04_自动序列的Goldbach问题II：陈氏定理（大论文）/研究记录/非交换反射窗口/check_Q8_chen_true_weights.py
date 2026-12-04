"""Exact finite checks for the two Q8 Chen decompositions in base three."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations, product
from math import gcd, prod


ONE = (1, 0)
I = (1, 1)
J = (1, 2)
LABELS = (ONE, I, J)
GROUP = tuple(product((1, -1), range(4)))
ODD_LABELS = tuple(label for label in GROUP if label[1] & 1)
CYCLE = {(1, 2), (2, 3), (3, 1)}


def multiply(x, y):
    sx, ax = x
    sy, ay = y
    sign = sx * sy
    if ax == 0 or ay == 0:
        return sign, ax | ay
    if ax == ay:
        return -sign, 0
    return (sign if (ax, ay) in CYCLE else -sign), ax ^ ay


def character_i(label):
    return 1 - 2 * (label[1] & 1)


def character_j(label):
    return 1 - 2 * (label[1] >> 1)


def digit_tables(limit):
    words = [ONE] * (limit + 1)
    sums = [0] * (limit + 1)
    twos = [0] * (limit + 1)
    for n in range(1, limit + 1):
        head, digit = divmod(n, 3)
        words[n] = multiply(words[head], LABELS[digit])
        sums[n] = sums[head] + digit
        twos[n] = twos[head] + (digit == 2)
    return words, sums, twos


def trits(value, width):
    digits = []
    for _ in range(width):
        value, digit = divmod(value, 3)
        digits.append(digit)
    assert value == 0
    return reversed(digits)


def reflected_word(value, width):
    result = ONE
    for digit in trits(value, width):
        result = multiply(result, LABELS[2 - digit])
    return result


def check_group_and_windows(words, twos):
    projections = 0
    for n in range(3**6):
        label = words[n]
        assert character_i(label) == (-1) ** n
        assert character_j(label) == (-1) ** twos[n]
        if n % 2:
            for target in ODD_LABELS:
                a = 1 + character_j(label) * character_j(target)
                b = 1 + label[0] * target[0]
                assert a * b == 4 * (label == target)
                projections += 1

    lock_cases = 0
    for width in range(1, 9):
        n = 3**width - 1
        parity = (width - 1) % 2
        for p in range(1, n, 2):
            assert (twos[p] + twos[n - p]) % 2 == parity
            lock_cases += 1
        forbidden = [
            (u, v)
            for u, v in product(ODD_LABELS, repeat=2)
            if character_j(u) * character_j(v) != (-1) ** parity
        ]
        assert len(forbidden) == 8

    reflected = 0
    for n in (10, 28, 80, 122, 360, 728):
        width = 1
        while 3**width <= n:
            width += 1
        h = 3**width - 1 - n
        assert h % 2 == 0
        for m in range(n + 1):
            assert reflected_word(m + h, width) == words[n - m]
            ratio = (-1) ** (width + m + h)
            assert character_j(words[n - m]) == ratio * character_j(words[m + h])
            reflected += 1

    for z in range(9):
        a, ap = (2, 3) if z == 0 else (1, 3) if z == 8 else (0, 1)
        assert 0 <= a < ap < 8
        assert (twos[a] + twos[ap] + twos[a + 1] + twos[ap + 1]) % 2 == 1
        for carry in (0, 1):
            assert (z + carry - a) // 9 == (z + carry - ap) // 9
    inverses = tuple((-sign, axis) if axis else (sign, axis) for sign, axis in LABELS)
    for translated in (LABELS, inverses):
        for left, right in product(GROUP, repeat=2):
            images = tuple(multiply(multiply(left, label), right) for label in translated)
            assert images != LABELS[::-1]
    print(
        f"PASS: {projections} odd-label projections, {reflected} exact complements, "
        f"{lock_cases} odd all-two targets/splits, 9 scalar mixed-window rows, "
        "128 failed scalar-style complement translations."
    )


def admissible_residues(n):
    return tuple(r for r in (1, 2) if (n - r) % 3)


def check_crt():
    rows = 0
    for n in range(14, 50, 2):
        residues = admissible_residues(n)
        assert Fraction(len(residues), 2) * (1 if n % 3 == 0 else 2) == 1
        for number in range(4):
            for factors in combinations((5, 7, 11), number):
                d = prod(factors)
                if gcd(d, n) != 1:
                    continue
                for r in residues:
                    for actual_residue in ((n - r) % 3, r):
                        hits = [
                            t
                            for t in range(1, 6 * d, 2)
                            if t % d == n % d and t % 3 == actual_residue
                        ]
                        assert len(hits) == 1 and gcd(hits[0], 6 * d) == 1
                        rows += 1
    print(f"PASS: {rows} unit CRT rows and the exact mod-3 compensation.")


def least_at_power(value, numerator, denominator):
    target = value**numerator
    low, high = 0, value
    while low + 1 < high:
        middle = (low + high) // 2
        if middle**denominator < target:
            low = middle
        else:
            high = middle
    return high


def factor_table(limit):
    smallest = list(range(limit + 1))
    for p in range(2, limit + 1):
        if p * p > limit:
            break
        if smallest[p] == p:
            for n in range(p * p, limit + 1, p):
                if smallest[n] == n:
                    smallest[n] = p
    factors = [()] * (limit + 1)
    for n in range(2, limit + 1):
        p = smallest[n]
        factors[n] = (p,) + factors[n // p]
    return factors


def sifted(factors, target, threshold):
    return all(p >= threshold or (6 * target) % p == 0 for p in factors)


@dataclass
class Ledger:
    lower: int = 0
    medium: int = 0
    first: int = 0
    last: int = 0
    first_switched: int = 0
    last_switched: int = 0
    first_small_prime: int = 0
    last_small_prime: int = 0
    exceptions: int = 0
    genuine: int = 0
    direct_twice_w: int = 0

    def verify(self):
        twice_w = 2 * self.lower - self.medium - self.first - 2 * self.last
        twice_w_star = (
            2 * self.lower - self.medium - self.first_switched - 2 * self.last_switched
        )
        assert twice_w == self.direct_twice_w
        assert self.first <= self.first_switched + self.first_small_prime
        assert self.last <= self.last_switched + self.last_small_prime
        assert twice_w >= twice_w_star - self.first_small_prime - 2 * self.last_small_prime
        assert 2 * self.genuine >= twice_w - 2 * self.exceptions


def check_sieve_target(n, words, sums, factors):
    z = least_at_power(n, 2, 21)
    y = least_at_power(n, 197, 600)
    w = least_at_power(n, 49, 200)
    assert 3 < z <= w < y
    residues = admissible_residues(n)
    model_mixed, model_double = defaultdict(Ledger), defaultdict(Ledger)
    repeated_triples = [0, 0]
    triples = [0, 0]

    for m in range(1, n, 2):
        r = m % 3
        if r not in residues:
            continue
        p = n - m
        fm = factors[m]
        first = len(fm) == 3 and z <= fm[0] < y <= fm[1]
        last = len(fm) == 3 and y <= fm[0]
        if first or last:
            slot = int(last)
            triples[slot] += 1
            repeated_triples[slot] += int(len(set(fm)) < 3)
        if not (first or last or len(factors[p]) == 1):
            continue
        exceptional = n % p == 0 or len(set(fm)) < len(fm)
        marked = sum(z <= ell < y and (6 * n) % ell != 0 for ell in set(fm))
        for book, value in ((model_mixed, sums[m] % 5), (model_double, words[m])):
            ledger = book[r, words[p], value]
            if first or last:
                if sifted(factors[p], n, w):
                    ledger.first_switched += int(first)
                    ledger.last_switched += int(last)
            if p > 3 and len(factors[p]) == 1:
                ledger.genuine += int(1 <= len(fm) <= 2 and fm[0] >= z)
                if sifted(fm, n, z):
                    ledger.lower += 1
                    ledger.medium += marked
                    ledger.first += int(first)
                    ledger.last += int(last)
                    ledger.exceptions += int(exceptional or m == 1)
                    ledger.first_small_prime += int(first and p < w)
                    ledger.last_small_prime += int(last and p < w)
                    ledger.direct_twice_w += 2 - marked - int(first) - 2 * int(last)
    for r, tag in product(residues, ODD_LABELS):
        for value in range(5):
            model_mixed[r, tag, value].verify()
        for value in ODD_LABELS:
            model_double[r, tag, value].verify()
    assert all(triples) and all(repeated_triples)
    print(
        f"PASS: N={n}, integer cuts z/w/y={z}/{w}/{y}, "
        f"two switch populations {tuple(triples)}, repeats {tuple(repeated_triples)}, "
        f"{len(residues) * 36} signed ledgers."
    )


if __name__ == "__main__":
    targets = (360000, 360002, 360004)
    word_table, digit_sums, count_twos = digit_tables(max(targets))
    check_group_and_windows(word_table, count_twos)
    check_crt()
    factorizations = factor_table(max(targets))
    for target in targets:
        check_sieve_target(target, word_table, digit_sums, factorizations)
