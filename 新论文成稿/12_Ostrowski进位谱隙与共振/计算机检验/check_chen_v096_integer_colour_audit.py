"""Exact checks for complete-host residues and the exceptional upper carry."""

from fractions import Fraction
from itertools import groupby, product
from math import gcd


def continuants(caps):
    q = [1]
    previous = 0
    for cap in caps:
        previous, following = q[-1], cap * q[-1] + previous
        q.append(following)
    return q


def greedy(value, q, caps):
    digits = [0] * len(caps)
    for i in reversed(range(len(caps))):
        digits[i], value = divmod(value, q[i])
    assert value == 0 and digits[0] < caps[0]
    for i in range(1, len(caps)):
        assert digits[i] <= caps[i]
        assert digits[i] < caps[i] or digits[i - 1] == 0
    return tuple(digits)


def check_cliff_cells():
    targets = (
        (12, 8, 2, 2),
        (15, 10, 3, 3),
        (16, 11, 3, 3),
        (18, 13, 4, 5),
    )
    visited = fibres = 0
    for D, v, length, b in targets:
        caps = tuple(i + 2 + (i % 3 == 0) for i in range(D))
        q = continuants(caps)
        k = v - 2 * length
        Q = q[k]
        upper_start = q[D - 1]
        n0 = upper_start + q[v]
        N = 2 * (n0 + Q)
        assert N % 2 == 0 and q[D - 1] <= N < q[D]
        assert q[v] + 3 * Q < q[v + 1]
        upper_word = greedy(upper_start, q, caps)[v + 1:]
        left, right = [], []
        lower_ordinary = []
        for u in range(Q):
            before = greedy(n0 - 1 - u, q, caps)
            after = greedy(n0 + u, q, caps)
            left_reflection = greedy(N - (n0 - 1 - u), q, caps)
            right_reflection = greedy(N - (n0 + u), q, caps)
            for word in (before, after, left_reflection, right_reflection):
                assert word[v + 1:] == upper_word
            left_pattern = tuple(
                caps[i] if (v - i) % 2 else 0 for i in range(k, v + 1)
            )
            assert before[k:v + 1] == left_pattern
            assert after[k:v + 1] == (0,) * (v - k) + (1,)
            assert before[:k] == greedy(Q - 1 - u, q, caps)[:k]
            assert after[:k] == greedy(u, q, caps)[:k]
            lower_ordinary.append(sum(after[b:k]))
            left.append(before)
            right.append(after)
            visited += 2

        left.reverse()
        for half in (left, right):
            for word, group in groupby(half, key=lambda digits: digits[b:]):
                group_count = sum(1 for _ in group)
                assert group_count == q[b - int(word[0] == caps[b])]
                fibres += 1

        left_values = [sum(word[b:v + 1]) for word in left]
        right_values = [sum(word[b:v + 1]) for word in right]
        assert sorted(sum(word[b:k]) for word in left) == sorted(lower_ordinary)
        assert sorted(sum(word[b:k]) for word in right) == sorted(lower_ordinary)
        mu_left = Fraction(sum(left_values), Q)
        mu_right = Fraction(sum(right_values), Q)
        gap = sum(caps[v - 1 - 2 * t] for t in range(length)) - 1
        assert mu_left - mu_right == gap
        values = left_values + right_values
        mean = Fraction(sum(values), len(values))
        variance = Fraction(sum(x*x for x in values), len(values)) - mean**2
        assert variance >= Fraction(gap**2, 4)
        first_moment = sum(abs(x - mean) for x in values) / len(values)
        assert first_moment >= Fraction(gap, 2)
        print(f"D={D}, N={N}: true common slice {2*Q}, depth-{b} cut, gap {gap}")
    print(f"exact two-leg greedy checks: {visited} pairs, {fibres} full finer fibres")


def check_complete_host_residues():
    tested = 0
    for h in (2, 4, 6, 8, 12, 16, 25, 32):
        for q0 in (0, 1, h - 1):
            for difference in range(1, h):
                if gcd(difference, h) != 1:
                    continue
                q1 = q0 + difference
                for u, t in product(range(h), repeat=2):
                    if u or t:
                        assert (u + t*q0) % h or (u + t*q1) % h
                        tested += 1

    relative_cuts = 0
    for h in (4, 16, 64):
        for exponent in (20, 1000, 10000):
            packet = Fraction(1, 1 << exponent)
            host = 10**16
            clipped = 37
            full_mass = host * packet / h**2
            clipped_mass = clipped * packet / h**2
            assert clipped_mass / full_mass == Fraction(clipped, host)
            relative_cuts += 1
    print(f"nonzero physical/first-colour two-slope combinations: {tested}")
    print(f"exact conditional cut cancellations down to mass 2^-10000: {relative_cuts}")


def check_exponents():
    for eta in (Fraction(1, 10), Fraction(1, 5), Fraction(6, 25)):
        regular_restoration = 2 * eta - Fraction(1, 2)
        carried_restoration = (5 * eta - 1) / 2
        assert regular_restoration < 0
        print(f"m=D^{eta}: regular exponent {regular_restoration}, "
              f"single clipped-centre exponent {carried_restoration} before logs")


if __name__ == "__main__":
    check_cliff_cells()
    check_complete_host_residues()
    check_exponents()
    print("PASS exact conditional residue and carry checks")
