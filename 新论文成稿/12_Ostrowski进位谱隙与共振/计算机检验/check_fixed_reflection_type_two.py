"""Exact finite checks for fixed_reflection_type_two_section.tex."""
from fractions import Fraction as Fr
from math import gcd
from random import Random

from check_structural_reflected_cubes import Numeration, add, scale, sub


def check_scales():
    shift = Fr(1, 8)
    short_mask = Fr(2, 5)
    long_mask = Fr(4, 5)
    delta = Fr(1, 1000)
    margin = Fr(1, 100000)
    transition = Fr(3, 5)
    top = 1 + shift + margin
    lower_top = 16 * delta
    high_width = (top - transition) / 12
    high_height = Fr(2, 25)
    final_height = Fr(1, 20)

    assert short_mask + shift < transition - margin
    assert 4 * high_height < transition
    assert 3 * high_height < short_mask
    assert 2 * high_height + top + margin < 1 + short_mask
    assert delta + high_width + 2 * margin < high_height
    # The ratio of successive low endpoints is (2/75)^(1/60).
    assert Fr(15, 16) ** 60 < lower_top / transition
    assert transition / 5 < shift
    assert 3 * transition / 5 < long_mask
    assert 7 * transition / 5 + margin < long_mask + shift
    assert delta + 4 * margin < Fr(3, 40) * lower_top
    assert 33 * delta + 4 * margin < final_height < shift
    assert 3 * final_height < long_mask
    assert top + margin + 2 * delta / 10 < 2
    assert 12 + 60 + 1 + 1 == 74
    print("Exact parameter checks: 12 high windows, 60 low, 1 final; U^74.")


def check_modular_scales():
    working = Fr(1, 2000)
    theorem = Fr(1, 4000)
    delta = Fr(1, 1000)
    margin = Fr(1, 100000)
    low_start = 16 * delta
    high_height = Fr(2, 25)
    top = Fr(9, 8) + working + margin

    assert theorem <= (1 - theorem) * working
    assert Fr(2, 5) + Fr(1, 8) + 2 * working < Fr(3, 5) - margin
    assert working + 2 * delta / 10 < delta
    assert 2 * delta / 10 + top + margin < 2 - working
    assert 4 * high_height + 2 * working < Fr(3, 5)
    assert 3 * high_height + working < Fr(2, 5)
    assert 2 * high_height + top + margin < Fr(1) + Fr(2, 5)
    assert delta + (top - Fr(3, 5)) / 12 + 2 * margin < high_height
    assert 2 * working < low_start / 5
    assert 2 * working < 3 * low_start / 5
    assert Fr(9, 25) + working < Fr(4, 5)
    assert Fr(3, 20) + 2 * working < min(1 - working, Fr(4, 5))
    print("Exact modular margins: dilation times working modulus <= T^(1/2000).")


def check_crt():
    count = 0
    for modulus in range(1, 32):
        for a in range(-modulus, modulus):
            for p in range(1, 31):
                for m in range(1, 31):
                    g = gcd(p, modulus)
                    expected = (p * m - a) % modulus == 0
                    translated = False
                    if a % g == 0:
                        h = gcd(a // g, modulus // g)
                        next_modulus = modulus // (g * h)
                        assert gcd(p // g, modulus // g) == 1
                        assert gcd(a // (g * h), next_modulus) == 1
                        translated = (m % h == 0 and
                                      ((p // g) * (m // h) - a // (g * h))
                                      % next_modulus == 0)
                    assert expected == translated
                    count += 1

    # Check that the support after shifting m by D*r can be grouped by m first.
    p_range = range(37, 81)
    m_range = range(89, 160)
    for D in (1, 5, 12):
        for a in (1, 13):
            assert gcd(a, D) == 1
            for r in (1, 2, 3):
                by_rows = set()
                for p in p_range:
                    if gcd(p, D) > 1:
                        continue
                    residue = (a * pow(p, -1, D)) % D
                    for m in m_range:
                        if (m % D == residue and m + D * r in m_range
                                and 4731 <= 2 * p * m
                                and 2 * p * (m + D * r) <= 19995):
                            by_rows.add((p, m))
                by_columns = set()
                for m in m_range:
                    if gcd(m, D) > 1 or m + D * r not in m_range:
                        continue
                    residue = (a * pow(m, -1, D)) % D
                    for p in p_range:
                        if (p % D == residue and 4731 <= 2 * p * m
                                and 2 * p * (m + D * r) <= 19995):
                            by_columns.add((p, m))
                assert by_rows and by_rows == by_columns
    print(f"{count} exact CRT splits and unit-class rearrangements verified.")


def cap_words():
    yield [2] + [1] * 71
    yield [5] + ([2, 2, 3, 3, 3, 2] * 12)
    yield [7] + ([3, 1, 5, 1, 2, 11, 1, 2] * 9)


def check_high_mask(system):
    q = system.q
    a, b = 13, 20
    assert q[a] - q[a - 1] > 31
    checked = 0
    for C, D in ((1, 1), (2, 2), (6, 3)):
        for h in range(1, 32):
            stride = C * h
            r_max = min(25, (q[a] - q[a - 1] - 1) // (stride * D))
            if r_max < 1:
                continue
            for high in (0, q[b], q[b + 2], q[b + 3] + q[b + 1]):
                for low in (1, q[a - 1] // 2, q[a - 1] - stride - 1):
                    n = stride * ((high + low + stride - 1) // stride)
                    prefix = system.low(n, b)
                    if prefix >= q[a - 1]:
                        continue
                    for r in {1, r_max}:
                        delta = stride * D * r
                        assert system.low(n + delta, b) == prefix + delta < q[a]
                        checked += 1
    # Using the full zero mask on the first leg can cross its low-word boundary.
    n = q[b] + q[a] - 1
    assert system.low(n, b) == q[a] - 1
    assert system.low(n + 1, b) == q[a]
    return checked


def tail_form(system, n, depth):
    value = (0, 0)
    for index, digit in system.digits(n):
        if index >= depth:
            value = add(value, scale(digit, system.error(index)))
    return value


def inside_with_margin(system, n, depth, radius):
    q = system.q
    orientation = (-1) ** depth
    terminal_positive = int(system.low(n, depth) >= q[depth - 1])
    tail = scale(orientation, tail_form(system, n, depth))
    e_current = scale(orientation, system.error(depth))
    e_previous = scale(-orientation, system.error(depth - 1))
    left_distance = add(tail, e_current)
    right_distance = sub(sub(e_previous, scale(terminal_positive, e_current)), tail)
    return (system.sign(sub(left_distance, radius)) > 0
            and system.sign(sub(right_distance, radius)) > 0)


def check_both_leg_carries(system):
    q = system.q
    a, c, d, b = 7, 15, 19, 27
    random = Random(177039)
    radius = add(scale((-1) ** (b - 1), system.error(b - 1)),
                 scale((-1) ** b, system.error(b)))

    def window(n):
        return tuple((index, digit) for index, digit in system.digits(n)
                     if c <= index < d)

    def allowed(n):
        high_digit = next((digit for index, digit in system.digits(n) if index == c), 0)
        length = q[c - 1] if high_digit == system.caps[c] else q[c]
        low = system.low(n, c)
        return (q[a] <= low < length - q[a]
                and inside_with_margin(system, n, d, radius))

    checked = 0
    for _ in range(120):
        n = q[b + 5] + random.randrange(q[d + 2])
        reflected = q[b + 6] + random.randrange(q[d + 2])
        for first_low, second_low in ((q[a] - 1, 0), (0, q[a] - 1)):
            high_shift = q[b] - q[b + 2]
            low_shift = first_low - second_low
            if not (allowed(n) and allowed(reflected)
                    and inside_with_margin(system, n + low_shift, d, radius)
                    and inside_with_margin(system, reflected - low_shift, d, radius)):
                continue
            first = q[b] + first_low
            second = q[b + 2] + second_low
            assert system.low(first, b) == first_low
            assert system.low(second, b) == second_low
            delta = high_shift + low_shift
            assert window(n) == window(n + delta)
            assert window(reflected) == window(reflected - delta)
            checked += 1
    assert checked > 20
    return checked


def check_frequency_split(system):
    e1, e2 = system.error(19), system.error(18)
    alpha = (1, 0)
    vectors = ((3, -1, 2, 1, -4), (2, 4, -2, -4, 0),
               (0, 0, 0, 0, 3), (0, 0, 5, -1, 1))
    for h1, h2, h3, h4, z in vectors:
        first = add(scale(h1, e1), scale(h2, e2))
        second = add(scale(h3, e1), scale(h4, e2))
        angle = scale(z, alpha)
        for m, r, h in ((13, 2, 1), (21, 6, 17), (110, 7, 29)):
            original = add(add(scale(h * m, first), scale(h * (m + r), second)),
                           scale(h * m, angle))
            folded = scale(h, add(scale(m, add(add(first, second), angle)),
                                  scale(r, second)))
            assert original == folded
    assert add(add(scale(2, e1), scale(4, e2)), add(scale(-2, e1), scale(-4, e2))) == (0, 0)

    for p in (1, 19, 1229):
        shifts = (-31, 12, 7, -5)
        for order in range(2, 5):
            assert sum((-1) ** mask.bit_count()
                       * (p + sum(shifts[i] for i in range(order) if (mask >> i) & 1))
                       for mask in range(1 << order)) == 0


def main():
    check_scales()
    check_modular_scales()
    check_crt()
    high_checks = 0
    carry_checks = 0
    for caps in cap_words():
        system = Numeration(caps)
        high_checks += check_high_mask(system)
        carry_checks += check_both_leg_carries(system)
        check_frequency_split(system)
    print(f"{high_checks} exact high-mask and {carry_checks} two-reflection carry checks.")
    print("Five-dimensional frequency split and linear twist cancellation verified.")


if __name__ == "__main__":
    main()
