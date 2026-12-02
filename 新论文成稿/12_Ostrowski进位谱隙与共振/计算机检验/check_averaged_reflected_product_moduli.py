"""Exact checks for the averaged fixed-reflection Type II module."""

from collections import Counter
from fractions import Fraction as Q
from functools import cmp_to_key
from itertools import product
from math import ceil, gcd, isqrt

from check_structural_reflected_cubes import Numeration, add, scale, sub


def check_exponents():
    etas = [Q(j, 1000) for j in range(1, 250)] + [Q(1, 4) - Q(1, 10**20)]
    for eta in etas:
        rho = (1 - 4 * eta) / 100
        delta = rho / 1000
        margin = delta / 100
        transition = 2 * eta + 5 * rho
        high_length, low_length = 3 * rho, 1 - eta - rho
        guard_height, base_height, high_height = delta / 10, rho / 4, rho / 2

        assert 16 * delta < transition < 1 + rho
        assert max(high_length, low_length) < 1 - eta
        assert eta + rho + margin < 1
        assert 2 * eta + high_length + rho < transition - margin
        assert 2 * guard_height < delta - margin
        assert 2 * eta + Q(1, 2) + 2 * guard_height < 1
        assert 2 * guard_height + eta + rho + 2 * margin < 1
        assert eta + 2 * guard_height < Q(1, 2)
        assert base_height < rho
        assert 2 * eta + 2 * base_height < low_length
        assert 2 * eta + 4 * high_height < transition
        assert eta + 3 * high_height < 1
        assert 2 * high_height - 2 * rho + 2 * margin < 0
        assert eta + 2 * high_height < transition

        # The height in the early low estimate has just one possible kink.
        low_endpoints = {16 * delta, transition}
        if 16 * delta <= rho <= transition:
            low_endpoints.add(rho)
        for endpoint in low_endpoints:
            height = min(endpoint / 4, rho / 4)
            assert 4 * delta <= height < rho
            assert 2 * height < endpoint
            # The largest coefficient exponent is eta + rho + b + l + margin.
            assert eta + rho + endpoint + 2 * height + margin < low_length
            assert 3 * delta + 4 * margin < height

        assert 4 * eta + Q(15, 2) * rho + margin < 1
        assert 2 * delta < base_height
        assert 2 * delta + 2 * margin < high_height
        assert 33 * delta + 4 * margin < base_height

    theta, eta, split = Q(109, 1000), Q(249, 1000), Q(111, 250)
    type_one_level, interval_power = Q(999, 1000), Q(999, 1000)
    sieve_level, inverse_threshold = Q(27, 250), 19
    assert Q(2, inverse_threshold) < sieve_level < theta < Q(1, 9)
    assert theta < eta * split
    assert 2 * split + theta < type_one_level * interval_power < 1
    assert theta + Q(1, 2) < 1
    assert Q(1, 4) / (2 + Q(1, 4)) == Q(1, 9)

    rho = (1 - 4 * eta) / 100
    delta = rho / 1000
    transition = 2 * eta + 5 * rho
    high_windows = ceil((1 + eta + rho + delta / 100 - transition) / delta)
    early_low_windows = ceil((transition - 16 * delta) / delta)
    print(f"Exact scale tests at {len(etas)} values of eta, approaching 1/4.")
    print(f"P18 instance: Gowers order {high_windows + early_low_windows + 2}, "
          f"Vaughan margins {eta * split - theta} and {1 - 2 * split - theta}, "
          f"sifting ratio {sieve_level * inverse_threshold}.")


def check_one_third_exponents():
    etas = [Q(j, 1000) for j in range(1, 334)] + [Q(1, 3) - Q(1, 10**20)]
    for eta in etas:
        rho = (1 - 3 * eta) / 100
        delta = rho / 1000
        margin = delta / 100
        shallow = (1 - eta) / 2
        transition = 2 * eta + 5 * rho
        low_length = 1 - eta - rho
        guard_height, base_height, high_height = delta / 10, rho / 4, rho / 2

        assert shallow - eta == 1 - 2 * eta - shallow == 50 * rho
        assert 16 * delta < transition < 1 + rho
        assert max(3 * rho, low_length) < 1 - eta
        assert eta + rho + margin < 1
        assert 2 * eta + 4 * rho < transition - margin
        assert 2 * guard_height < delta - margin
        assert 2 * eta + shallow + 2 * guard_height < 1
        assert eta + 2 * guard_height < shallow
        assert 2 * guard_height + eta + rho + 2 * margin < 1
        assert 2 * eta + 2 * base_height < low_length
        assert 2 * eta + 4 * high_height < transition
        assert eta + 3 * high_height < 1
        assert 2 * high_height - 2 * rho + 2 * margin < 0
        assert eta + 2 * high_height < transition

        endpoints = {16 * delta, transition}
        for change in (rho, shallow):
            if 16 * delta <= change <= transition:
                endpoints.add(change)
        for endpoint in endpoints:
            height = min(endpoint / 4, rho / 4)
            assert 4 * delta <= height < rho
            assert 2 * height < endpoint
            assert eta + endpoint + 3 * height + margin < 1
            assert height < low_length
            assert 3 * delta + 4 * margin < height
            if endpoint <= shallow:
                assert 2 * eta + endpoint + 2 * rho + 2 * height + margin < 1
            if endpoint >= shallow:
                assert eta + rho + 2 * height < endpoint
                assert 2 * eta + rho + height < 1
                assert eta + endpoint + 2 * height + margin < 1

        assert 2 * delta < base_height
        assert 2 * delta + 2 * margin < high_height
        assert 33 * delta + 4 * margin < base_height

    theta, eta, split = Q(14, 100), Q(327, 1000), Q(429, 1000)
    type_one_level, interval_power = Q(1999, 2000), Q(1999, 2000)
    sieve_level, inverse_threshold = Q(138, 1000), 15
    assert Q(2, inverse_threshold) < sieve_level < theta < Q(1, 7)
    assert theta < eta * split
    assert 2 * split + theta < type_one_level * interval_power < 1
    assert theta + Q(1, 2) < 1
    assert Q(1, 3) / (2 + Q(1, 3)) == Q(1, 7)
    print(f"One-third range: exact scale tests at {len(etas)} values of eta.")
    print(f"P14 instance: Vaughan margins {eta * split - theta} and "
          f"{1 - 2 * split - theta}, sifting ratio {sieve_level * inverse_threshold}.")


def floor_form(system, form):
    u, v = form
    before = (u * system.p[-2] + v * system.q[-2]) // system.q[-2]
    after = (u * system.p[-1] + v * system.q[-1]) // system.q[-1]
    assert before == after
    return before


def label_block():
    # Two distinct d produce the same d^2*k_d within the same (D, C) block.
    lower_modulus, lower_product = 8, 256
    choices = {d: ceil(Q(lower_product, d)) + d % 4
               for d in range(lower_modulus, 2 * lower_modulus)}
    choices.update({10: 36, 12: 25})
    labels = {d: k * d * d for d, k in choices.items()}
    multiplicities = Counter(labels.values())
    assert labels[10] == labels[12] == 3600
    assert multiplicities[3600] == 2
    assert all(lower_product <= choices[d] * d < 2 * lower_product for d in labels)
    assert max(labels.values()) < 4 * lower_modulus * lower_product
    for value, multiplicity in multiplicities.items():
        square_divisors = sum(value % (d * d) == 0 for d in range(1, isqrt(value) + 1))
        assert multiplicity <= square_divisors
    return lower_modulus, lower_product, multiplicities


def check_modulus_spacing(system):
    lower_modulus, lower_product, multiplicities = label_block()
    tests = 0
    for r, coefficient in product((1, 2, 5, 11), (-121, -7, 1, 83)):
        slopes = [r * coefficient * value for value in multiplicities]
        forms = [(n, -floor_form(system, (n, 0))) for n in slopes]
        forms.sort(key=cmp_to_key(lambda x, y: system.sign(sub(x, y))))
        next_forms = forms[1:] + [add(forms[0], (0, 1))]
        separation_denominator = 16 * lower_modulus * lower_product * r * abs(coefficient)
        for left, right in zip(forms, next_forms):
            gap = sub(right, left)
            assert system.sign(sub(scale(separation_denominator, gap), (0, 1))) > 0
            tests += 1
    print(f"{tests} consecutive/wrap gaps checked with exact circle comparisons, "
          "including the colliding dilation labels at d=10,12.")


def floor_inverse_interval(system, length, slope):
    u, v = slope
    lo = Q(u * system.p[-2], system.q[-2]) + v
    hi = Q(u * system.p[-1], system.q[-1]) + v
    assert lo > 0 and hi > 0
    before, after = length // lo, length // hi
    assert before == after
    return before


def check_real_label_count(system):
    lower_modulus, lower_product, multiplicities = label_block()
    range_length = 4 * lower_modulus * lower_product
    vectors = ((0, 1), (2, -1), (-3, 1))
    tests = 0
    for depth, (x, y), r, t in product((4, 7, 12), vectors, (1, 5, 17),
                                         (Q(1, 2), Q(1, 17), Q(1, 601))):
        frequency = add(scale(x, system.error(depth)), scale(y, system.error(depth - 1)))
        positive_slope = scale(r * system.sign(frequency), frequency)
        centers = Counter()
        observed_with_multiplicity = 0
        for label, multiplicity in multiplicities.items():
            position = scale(label, positive_slope)
            nearest = floor_form(system, add(position, (0, Q(1, 2))))
            centered = sub(position, (0, nearest))
            if system.sign(add(centered, (0, t))) >= 0 and system.sign(sub(centered, (0, t))) <= 0:
                centers[nearest] += 1
                observed_with_multiplicity += multiplicity

        inverse_bound = 1 + floor_inverse_interval(system, 2 * t, positive_slope)
        center_bound = 1 + floor_form(system, add(scale(range_length, positive_slope), (0, 2 * t)))
        assert all(count <= inverse_bound for count in centers.values())
        assert len(centers) <= center_bound
        assert observed_with_multiplicity <= inverse_bound * center_bound * max(multiplicities.values())
        tests += 1
    print(f"{tests} real-frequency inverse interval counts checked at true convergent depths.")


def check_frequency_fold(system):
    depth = 18
    e_here, e_old = system.error(depth), system.error(depth - 1)
    choices = ((1, 1), (5, 3), (10, 36), (12, 25), (26, 11))
    vectors = ((1, 2, 3, 4, 5), (-3, 1, 3, -1, 0),
               (0, 0, 1, -3, 0), (0, 0, 0, 0, 7))
    tests = 0
    for (d, dilation), (h1, h2, j1, j2, ell), m, r, h in product(
            choices, vectors, (31, 121), (1, 7), (1, 9)):
        first = add(add(scale(h1, e_here), scale(h2, e_old)), (ell, 0))
        second = add(scale(j1, e_here), scale(j2, e_old))
        total = add(first, second)
        a1, a2 = total[0], second[0]
        c = dilation * d
        original = scale(c * h, add(scale(m, first), scale(m + d * r, second)))
        folded = h * (c * m * a1 + dilation * d * d * r * a2)
        assert original[0] == folded
        if a1 == 0:
            assert total == (0, 0) and a2 != 0
            if d > 1:
                assert original[0] != h * (dilation * d * r * a2)
        tests += 1
    print(f"{tests} exact frequency folds, with the missing d-factor mutation checked.")


def check_progression_normalization():
    p_count, m_count = 32, 64
    p_range, m_range = range(p_count, 2 * p_count), range(m_count, 2 * m_count)
    shifts = 5
    cases = ((1, 0, 1), (5, 3, 2), (6, 5, 3), (9, 4, 2), (11, 7, 4))
    tests = 0
    for d, residue, dilation in cases:
        lo = dilation * (p_count * m_count + 39 * d)
        hi = dilation * (p_count * m_count + 2865 - 21 * d)

        def value(p, m):
            n = dilation * p * m
            if m not in m_range or not lo <= n <= hi:
                return 0
            return 1 - 2 * ((n + m.bit_count()) % 2)

        rows = {}
        for p in p_range:
            if gcd(p, d) == 1:
                m_residue = residue * pow(p, -1, d) % d
                rows[p] = {m // d: value(p, m) for m in m_range if m % d == m_residue}

        left = m_count // d - shifts
        right = 2 * m_count // d + shifts
        diagonal = sum(x * x for row in rows.values() for x in row.values())
        rectangular_square = sum(sum(row.get(j + h, 0) for h in range(shifts))**2
                                 for row in rows.values() for j in range(left, right))
        expanded = shifts * diagonal
        for r in range(1, shifts):
            row_first = sum(x * row.get(j + r, 0)
                            for row in rows.values() for j, x in row.items())
            column_first = sum(value(p, m) * value(p, m + d * r)
                               for m in m_range if gcd(m, d) == 1
                               for p in p_range if (p * m - residue) % d == 0)
            assert row_first == column_first
            expanded += 2 * (shifts - r) * column_first
            tests += 1
        assert rectangular_square == expanded
        row_prefactor = p_count * Q(m_count, d) / shifts
        outer_count = m_count * shifts
        inner_normalization = Q(p_count, d)
        assert row_prefactor * outer_count * inner_normalization == Q(p_count * m_count, d)**2
    print(f"{tests} signed progression rearrangements and {len(cases)} normalization checks.")


def check_nonunit_split():
    tests = 0
    for d in range(1, 19):
        for a, p, m in product(range(d), range(9, 19), range(13, 26)):
            g = gcd(p, d)
            direct = (p * m - a) % d == 0
            split = False
            if a % g == 0:
                h = gcd(a // g, d // g)
                modulus = d // (g * h)
                assert gcd(a // (g * h), modulus) == 1
                assert gcd(p // g, d // g) == 1
                split = (m % h == 0 and
                         (p // g * (m // h) - a // (g * h)) % modulus == 0)
                assert Q(9, g) * Q(13, h) / modulus == Q(9 * 13, d)
            assert direct == split
            tests += 1
    print(f"{tests} exact CRT and normalization checks for the nonunit split.")


def main():
    system = Numeration([2] * 80)
    check_exponents()
    check_one_third_exponents()
    check_modulus_spacing(system)
    check_real_label_count(system)
    check_frequency_fold(system)
    check_progression_normalization()
    check_nonunit_split()


if __name__ == "__main__":
    main()
