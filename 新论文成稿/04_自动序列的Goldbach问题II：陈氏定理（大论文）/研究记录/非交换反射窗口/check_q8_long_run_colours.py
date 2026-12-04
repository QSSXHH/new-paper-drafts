"""Exact long-run quaternion sign, carrier and fringe-recursion checks."""

from collections import Counter
from functools import lru_cache


@lru_cache(maxsize=None)
def sign2(n):
    sign = 1
    while n:
        n, digit = divmod(n, 3)
        if digit == 2:
            sign = -sign
    return sign


def last_nonzero(n):
    zeros = 0
    while n % 3 == 0:
        zeros += 1
        n //= 3
    return zeros, n % 3


def middle_sign(K, P, C, incoming, word):
    if (C == P - 1 and incoming == 0) or (C == 0 and incoming == 1):
        return (-1) ** K
    if C == 0:
        zeros, digit = last_nonzero(word)
        return (-1) ** (K + zeros + int(digit == 1))
    twos, raised_digit = last_nonzero(word + 1)
    return (-1) ** (K + twos + int(raised_digit == 1))


def outer_sign(A, C, h, v, c, R):
    outgoing = int(C == 0)
    other_high = A - h - outgoing
    assert other_high >= 0
    return (-1) ** ((1 - h - v) % 2) * (
        sign2(h) * sign2(other_high) * sign2(v) * sign2((c - v) % R)
    )


def replay_regular_targets():
    split_count = 0
    targets = 0
    cells = 0
    for K in range(2, 5):
        P = 3 ** K
        for B in range(3):
            R = 3 ** B
            for A in range(9):
                for C in (0, P - 1):
                    if A == 0 and C == 0:
                        continue
                    for c in range(R):
                        N = R * (A * P + C) + c
                        if N % 2:
                            continue
                        targets += 1
                        regular_counts = Counter()
                        for n in range(1, N, 2):
                            other = N - n
                            if n % 3 == 0 or other % 3 == 0:
                                continue
                            h, tail = divmod(n, R * P)
                            word, v = divmod(tail, R)
                            if not 1 <= word <= P - 2:
                                continue
                            incoming = int(v > c)
                            predicted = (
                                outer_sign(A, C, h, v, c, R)
                                * middle_sign(K, P, C, incoming, word)
                            )
                            assert predicted == sign2(n) * sign2(other)
                            regular_counts[h, v, predicted] += 1
                            split_count += 1

                        nonempty = {(h, v) for h, v, _ in regular_counts}
                        for h, v in nonempty:
                            cells += 1
                            incoming = int(v > c)
                            aligned = (C == P - 1) != bool(incoming)
                            expected = (
                                outer_sign(A, C, h, v, c, R) * (-1) ** K
                            )
                            observed = {
                                phase for phase in (-1, 1)
                                if regular_counts[h, v, phase]
                            }
                            assert observed == ({expected} if aligned else {-1, 1})
                            for phase in observed:
                                denominator = 6 if B == 0 else (2 if aligned else 4)
                                count = regular_counts[h, v, phase]
                                assert abs(denominator * count - P) <= denominator * (K + 2)
    return targets, split_count, cells


@lru_cache(maxsize=None)
def fringe_sum(A):
    if A == -1:
        return 0
    return sum((-1) ** (h % 2) * sign2(h) * sign2(A - h) for h in range(A + 1))


def replay_fringe():
    sharp = []
    for A in range(1025):
        q, d = divmod(A, 3)
        predicted = (fringe_sum(q), fringe_sum(q - 1), -3 * fringe_sum(q))[d]
        assert fringe_sum(A) == predicted
        if A % 2:
            continue
        remaining = A
        while remaining % 3 == 2:
            remaining //= 3
        if remaining == 0:
            assert abs(fringe_sum(A)) == A + 1
        else:
            assert 7 * abs(fringe_sum(A)) <= 3 * (A + 1)
            if 7 * abs(fringe_sum(A)) == 3 * (A + 1):
                sharp.append(A)
    assert sharp[0] == 6
    return sharp


def replay_deep_borrow():
    for K in range(4, 21):
        N = 6 * 3 ** K + 2
        first = 6 * 3 ** (K - 2) + 1
        second = 12 * 3 ** (K - 2) + 1
        assert first % (2 * 3 ** (K - 1)) == second % (2 * 3 ** (K - 1))
        assert first % 2 == second % 2 == 1
        assert first % 3 == second % 3 == (N - first) % 3 == (N - second) % 3 == 1
        assert sign2(first) * sign2(N - first) == -sign2(second) * sign2(N - second)


def main():
    targets, splits, cells = replay_regular_targets()
    sharp = replay_fringe()
    replay_deep_borrow()
    print(f"{targets} even long-run targets, {splits} regular unit splits, {cells} sign cells")
    print(f"1025 exact fringe recurrences; sharp ratio 3/7 at {sharp}")
    print("17 deep-borrow pairs sharing short leading and trailing cells")


if __name__ == "__main__":
    main()
