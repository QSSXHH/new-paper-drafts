"""Verify exact layer phases and real-tail margins for the two zero witnesses."""

from math import comb


ORDERS = (2, 3, 4, 8, 9, 16, 33, 74, 128)


def continuants(caps):
    terms = [1]
    prior = 0
    for cap in caps:
        terms.append(cap * terms[-1] + prior)
        prior = terms[-2]
    return terms


def digits(value, denominators, caps):
    assert 0 <= value < denominators[len(caps)]
    word = [0] * len(caps)
    for index in reversed(range(len(caps))):
        word[index], value = divmod(value, denominators[index])
    assert value == 0
    assert 0 <= word[0] < caps[0]
    for index in range(1, len(caps)):
        assert 0 <= word[index] <= caps[index]
        if word[index] == caps[index]:
            assert word[index - 1] == 0
    return word


def sign(value):
    return (value > 0) - (value < 0)


def quadratic_sign(pair):
    # The pair denotes a+b alpha for alpha=(sqrt(5)-1)/2.
    a, b = pair
    rational = 2 * a - b
    radical = b
    if rational == 0 or radical == 0 or sign(rational) == sign(radical):
        return sign(rational or radical)
    heavier = sign(rational * rational - 5 * radical * radical)
    assert heavier != 0
    return sign(rational) if heavier > 0 else sign(radical)


def plus(left, right):
    return left[0] + right[0], left[1] + right[1]


def scale(number, value):
    return number * value[0], number * value[1]


def less(left, right):
    return quadratic_sign(plus(right, scale(-1, left))) > 0


def golden_errors(length):
    alpha_power = (1, 0)
    output = []
    for _ in range(length):
        a, b = alpha_power
        alpha_power = (b, a - b)
        output.append(alpha_power)
    return output


def check_real_guard(s, d_index, p, nu, final_target):
    errors = golden_errors(max(nu, final_target) + 1)
    e_d, e_p = errors[d_index], errors[p]
    uncertainty = scale(2, errors[nu - 1])
    target_bound = scale(2, errors[final_target])
    assert less((0, 0), uncertainty)
    assert less(scale(64, uncertainty), e_p)
    assert less(scale(8, target_bound), e_p)
    assert less(scale(8 * (s + 2), e_p), e_d)
    smallest = plus(e_p, scale(-1, uncertainty))
    largest = scale(s + 1, plus(e_p, uncertainty))
    assert less(target_bound, smallest)
    assert less(plus(largest, target_bound), e_d)


def check_witness(s, depth, leading_caps):
    power = (4 * (s + 2) - 1).bit_length()
    span = 89 + 24 * power
    g = depth + 2 * power
    b = g + 3
    h = depth + 7 + 4 * power
    u = depth + 8 + 6 * power
    ell = u + 4
    d_index = ell + 4
    p = d_index + 3 + 2 * power
    nu = d_index + 1 + 2 * power + 18
    target_zero_end = depth + 28 + 8 * power
    assert p == target_zero_end - 9
    assert nu <= depth + min(span, 28 + 8 * power + 2 * power + 18)

    caps = [1] * (depth + span + 1)
    caps[:depth] = leading_caps
    denominators = continuants(caps)
    d = denominators[h]
    carry_base = denominators[g]
    incoming_max = denominators[depth] - 1
    assert s * d < denominators[u - 1]
    assert carry_base > denominators[depth]

    left_plus = denominators[ell]
    left_minus = denominators[ell] + denominators[ell + 2]
    right_plus = denominators[ell + 1] + denominators[ell + 3]
    right_minus = denominators[ell - 1] + denominators[ell + 2]
    assert left_plus + right_plus == left_minus + right_minus == denominators[d_index]
    expected = ((0, (-1) ** s), (-(-1) ** s, 0))
    directions = (
        (left_plus, left_minus, right_plus, right_minus),
        (right_plus, right_minus, left_plus, left_minus),
    )
    for axis, (x_plus, x_minus, h_plus, h_minus) in enumerate(directions):
        for high in (x_plus, x_minus):
            base = digits(high - s * d, denominators, caps)
            assert all(bit == 0 for bit in base[:b])
        signed_total = [0, 0]
        for j in range(s + 1):
            unused = (s - j) * d
            expected_layer = None
            for bottom in (carry_base, carry_base + j * incoming_max,
                           carry_base + (j + 1) * incoming_max):
                assert 0 < bottom < denominators[b - 1]
                for target_low in (-denominators[depth], 0, denominators[depth]):
                    reflected_bottom = bottom - target_low
                    assert 0 < reflected_bottom < denominators[b - 1] < d
                    values = (x_plus - unused + bottom, x_minus - unused + bottom,
                              h_plus + unused - reflected_bottom,
                              h_minus + unused - reflected_bottom)
                    assert all(0 <= value < denominators[d_index] for value in values)
                    counts = [sum(digits(value, denominators, caps)) for value in values]
                    layer = counts[0] - counts[1], counts[2] - counts[3]
                    if expected_layer is None:
                        expected_layer = layer
                    assert layer == expected_layer
            for coordinate, change in enumerate(expected_layer):
                signed_total[coordinate] += (-1) ** j * comb(s, j) * change
        assert tuple(signed_total) == expected[axis]
        for modulus in (2, 3, 5, 7, 16):
            for reflected_sign in (-1, 1):
                phase = signed_total[0] + reflected_sign * signed_total[1]
                assert phase % modulus != 0

    check_real_guard(s, d_index, p, nu, target_zero_end - 1)


def main():
    for s in ORDERS:
        for depth in (2, 3, 11):
            fib = [1] * depth
            mixed = [2 + (i % 3) for i in range(depth)]
            check_witness(s, depth, fib)
            check_witness(s, depth, mixed)
        print(f"order {s} verified at three depths and on two incoming cap patterns")
    print("The hard phase pairs (1,1) and (1,-1) passed for moduli 2, 3, 5, 7, 16.")
    print("All phase and real-tail checks used exact integer and quadratic arithmetic.")


if __name__ == "__main__":
    main()
