"""Replay the integer carry cells behind the digit-restricted Chen bound."""

from collections import Counter
from itertools import product
from math import gcd, lcm


def digits(n, q):
    while n:
        n, digit = divmod(n, q)
        yield digit


def sum_digits(n, q):
    return sum(digits(n, q))


def subtraction(lo, hi, q, places, borrow=0):
    count = 0
    for _ in range(places):
        lo, left_digit = divmod(lo, q)
        hi, right_digit = divmod(hi, q)
        borrow = int(right_digit + borrow > left_digit)
        count += borrow
    return count, borrow


def complete_word_buckets(q, length, modulus):
    counts = [1] + [0]*(modulus - 1)
    for _ in range(length):
        next_counts = [0]*modulus
        for residue, count in enumerate(counts):
            for digit in range(q):
                next_counts[(residue + digit) % modulus] += count
        counts = next_counts
    return counts


def check_target(q, u, k, core, low, r):
    H = q**k
    n = core*H + low + (H - q**u if r == q-1 else 0)
    if not n or n % 2:
        return 0, 0, 0
    length = max(k, len(tuple(digits(n, q))))
    m1, m2 = 4, 6
    modulus = lcm(m1, m2)
    # Include smaller carry moduli to exercise the stabilization lemma.
    moduli = (1, 2, 3)
    t = min(k-u, max(moduli))
    assert t >= 1
    low_mod = q**(u+t)
    beta = int(r == 0)
    upper = {}
    for P in range(core+1):
        top_count, end = subtraction(core, P, q, length+1-k, beta)
        assert (end == 0) == (P <= core-beta)
        if not end:
            upper[P] = top_count
    lower = {}
    for low_word in range(low_mod):
        low_count, borrow = subtraction(n, low_word, q, u+t)
        if borrow == beta and gcd(low_word*(n-low_word), q) == 1:
            lower[low_word] = low_count + beta*(k-u-t)

    all_support = set()
    stable_support = set()
    actual = Counter()
    unresolved = 0
    for x in range(n+1):
        low_word = x % low_mod
        P = x//H
        _, at_cut = subtraction(n, x, q, u+t)
        c, end = subtraction(n, x, q, length+1)
        assert end == 0
        if at_cut != beta:
            assert (low_word//q**u == (q**t-1 if r else 0))
            unresolved += 1
        if gcd(x*(n-x), q) != 1:
            continue
        all_support.add(c)
        sx, sy = sum_digits(x, q), sum_digits(n-x, q)
        assert sx + sy == sum_digits(n, q) + (q-1)*c
        if at_cut == beta:
            assert c == lower[low_word] + upper[P]
            stable_support.add(c)
            actual[sx % m1, sy % m2] += 1
    assert unresolved <= (n//low_mod+1)*q**u
    for d in moduli:
        if k-u >= d:
            assert {c % d for c in all_support} == {c % d for c in stable_support}

    expected = Counter()
    free = complete_word_buckets(q, k-u-t, modulus)
    for low_word, low_count in lower.items():
        for P, top_count in upper.items():
            for mid_class, mass in enumerate(free):
                sx_class = (sum_digits(low_word, q) + sum_digits(P, q) + mid_class) % modulus
                sy_class = (sum_digits(n, q) + (q-1)*(low_count+top_count) - sx_class) % m2
                if mass:
                    expected[sx_class % m1, sy_class] += mass
    assert actual == expected
    return n+1, len(lower)*len(upper), 1


def supported_pair_set(n, q, m1, m2):
    return {(sum_digits(x, q) % m1, sum_digits(n-x, q) % m2)
            for x in range(1, n) if gcd(x*(n-x), q) == 1}


def main():
    values = [0, 0, 0]
    for q, u, k, core, kind in product(range(2, 11), (1, 2),
                                      (4, 5), (0, 1, 3), (0, 1)):
        if q**k > 12_000 or (not core and not kind):
            continue
        for low in sorted({0, 1, 2, q**u//2, q**u-2, q**u-1}):
            if low >= q**u:
                continue
            r = q-1 if kind else 0
            for i, count in enumerate(check_target(q, u, k, core, low, r)):
                values[i] += count

    for k in range(4, 10):
        assert supported_pair_set(3*(2**k)+2, 2, 2, 2) == set(product((0, 1), repeat=2))
    for k in range(3, 6):
        pairs = supported_pair_set(6**k+4, 6, 2, 2)
        assert pairs == {(a, b) for a, b in product((0, 1), repeat=2)
                         if (a+b-(k+1)) % 2 == 0}

    print(f"{values[2]} target words; {values[0]} exact subtractions and {values[1]} stabilized cells")
    print("Complete-word digit counts agree with enumeration")
    print("Binary unlocked family and composite-base locked family confirmed")


if __name__ == "__main__":
    main()
