"""Replay the exact ternary quaternion certificate and its carry endpoints."""

from itertools import combinations
from math import comb

IDENTITY = (0, 0, 0)
LABELS = (IDENTITY, (0, 1, 0), (0, 0, 1))


def multiply(left, right):
    sign, i, j = left
    other_sign, other_i, other_j = right
    return (
        sign ^ other_sign ^ (i & other_i) ^ (j & other_j) ^ (j & other_i),
        i ^ other_i,
        j ^ other_j,
    )


def word_values(width):
    values = [IDENTITY]
    for _ in range(width):
        values = [multiply(prefix, label) for prefix in values for label in LABELS]
    return values


def center_sign(before, after):
    if before[1:] != after[1:]:
        return None
    return before[0] ^ after[0]


def left_pair_sign(labels, first, second):
    low = center_sign(labels[first], labels[second])
    high = center_sign(labels[first + 1], labels[second + 1])
    if low is not None and high is not None and low != high:
        return low
    return None


def reflected_pair_sign(labels, target, first, second):
    modulus = len(labels)
    signs = []
    for offset in (0, 1):
        carry, word = divmod(target + offset - first, modulus)
        other_carry, other_word = divmod(target + offset - second, modulus)
        sign = center_sign(labels[word], labels[other_word])
        if carry != other_carry or sign is None:
            return None
        signs.append(sign)
    if signs[0] == signs[1]:
        return signs[0]
    return None


def certificate(width):
    labels = word_values(width)
    modulus = len(labels)
    left_pairs = []
    for first, second in combinations(range(modulus - 1), 2):
        left_sign = left_pair_sign(labels, first, second)
        if left_sign is not None:
            left_pairs.append((first, second, left_sign))
    witnesses = {}
    for target in range(modulus):
        for first, second, left_sign in left_pairs:
            reflected_sign = reflected_pair_sign(labels, target, first, second)
            if reflected_sign is not None:
                witnesses[target] = first, second, left_sign, reflected_sign
                break
    return len(left_pairs), witnesses


def verify_seven_pair_cover():
    labels = word_values(5)
    pairs = [(71, 107), (80, 116), (125, 161), (20, 40), (7, 11), (8, 80), (1, 47)]
    uncovered = set(range(len(labels)))
    counts = []
    for first, second in pairs:
        assert left_pair_sign(labels, first, second) is not None
        hits = {
            target for target in uncovered
            if reflected_pair_sign(labels, target, first, second) is not None
        }
        counts.append(len(hits))
        uncovered -= hits
    assert not uncovered
    assert counts == [105, 73, 33, 16, 8, 7, 1]
    return counts


def verify_carry_endpoints(witnesses):
    radix_power = len(witnesses)
    high_labels = word_values(5)
    reset_checks = 0
    endpoint_checks = 0
    for order in range(1, 9):
        reset_size = 3
        while reset_size < 2 * order + 3:
            reset_size *= 3
        for target_low in range(reset_size):
            digit = 0 if target_low >= order + 1 else target_low + 1
            expected_borrow = int(target_low <= order)
            for carry in range(order + 1):
                for borrow in (0, 1):
                    outgoing, left_word = divmod(digit + carry, reset_size)
                    reflected = (target_low - left_word - borrow) // reset_size
                    assert outgoing == 0 and reflected == -expected_borrow
                    reset_checks += 1

        low_size = 3
        while low_size <= order:
            low_size *= 3
        for target_low in range(low_size):
            for borrow in (0, 1):
                target_low_with_borrow = target_low - borrow
                minimum = (target_low_with_borrow - low_size) // low_size
                for target_high in range(radix_power):
                    first, second, expected_left, expected_right = witnesses[
                        (target_high + minimum) % radix_power
                    ]
                    target = target_high * low_size + target_low_with_borrow
                    total_sign = 0
                    for weight in range(order + 1):
                        low = low_size - order + weight
                        left_x = first * low_size + low
                        right_x = second * low_size + low
                        first_high, first_low = divmod(left_x, low_size)
                        second_high, second_low = divmod(right_x, low_size)
                        assert first_low == second_low
                        left_sign = center_sign(high_labels[first_high], high_labels[second_high])
                        assert left_sign == expected_left ^ int(weight == order)
                        first_carry, first_word = divmod(target - left_x, radix_power * low_size)
                        second_carry, second_word = divmod(target - right_x, radix_power * low_size)
                        assert first_carry == second_carry and first_carry in (-1, 0)
                        first_high, first_low = divmod(first_word, low_size)
                        second_high, second_low = divmod(second_word, low_size)
                        assert first_low == second_low
                        right_sign = center_sign(high_labels[first_high], high_labels[second_high])
                        assert right_sign == expected_right
                        total_sign ^= (comb(order, weight) % 2) * (left_sign ^ right_sign)
                        endpoint_checks += 1
                    assert total_sign == 1
    return reset_checks, endpoint_checks


def main():
    _, shorter = certificate(4)
    assert set(range(81)) - shorter.keys() == {19, 28, 37, 55, 64, 73}
    left_pairs, witnesses = certificate(5)
    assert left_pairs == 1092
    assert set(witnesses) == set(range(243))
    cover = verify_seven_pair_cover()
    print(f"seven-pair new coverage={cover}")
    resets, endpoints = verify_carry_endpoints(witnesses)
    print(f"left pairs={left_pairs}, all five-digit targets={len(witnesses)}")
    print(f"synchronizing endpoints={resets}, real paired cube endpoints={endpoints}")


if __name__ == "__main__":
    main()
