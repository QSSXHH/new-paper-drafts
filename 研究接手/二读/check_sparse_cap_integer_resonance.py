"""Exact checks of completed continued fractions at the integer endpoints."""

from itertools import product


def continuants(caps):
    denominators = [1]
    numerators = [0]
    older_q, older_p = 0, 1
    for cap in caps:
        denominators.append(cap * denominators[-1] + older_q)
        numerators.append(cap * numerators[-1] + older_p)
        older_q, older_p = denominators[-2], numerators[-2]
    return denominators, numerators


def plus(left, right):
    return left[0] + right[0], left[1] + right[1]


def times(multiplier, pair):
    return multiplier * pair[0], multiplier * pair[1]


def minus(left, right):
    return plus(left, times(-1, right))


def sign(pair):
    # The pair is a+b*xi, where xi=(sqrt(5)-1)/2.
    a, b = pair
    rational = 2 * a - b
    if not rational or not b or (rational > 0) == (b > 0):
        value = rational or b
        return (value > 0) - (value < 0)
    heavier = rational if rational * rational > 5 * b * b else b
    return (heavier > 0) - (heavier < 0)


def absolute(pair):
    return times(-1 if sign(pair) < 0 else 1, pair)


def legal_digits(value, denominators, caps):
    assert 0 <= value < denominators[-1]
    digits = [0] * len(caps)
    for index in range(len(caps) - 1, -1, -1):
        digits[index], value = divmod(value, denominators[index])
    assert value == 0 and digits[0] < caps[0]
    for index in range(1, len(caps)):
        assert digits[index] <= caps[index]
        if digits[index] == caps[index]:
            assert digits[index - 1] == 0
    return digits


def phase_blocks(caps, denominators, numerators, modulus):
    cutoffs = sorted({0, len(caps), *(i + 1 for i, cap in enumerate(caps) if cap % modulus)})
    blocks = []
    for start, end in zip(cutoffs, cutoffs[1:]):
        q0, q1 = denominators[start:start + 2]
        p0, p1 = numerators[start:start + 2]
        determinant = q0 * p1 - q1 * p0
        assert abs(determinant) == 1
        a = determinant * (p1 - p0)
        b = determinant * (q0 - q1)
        for index in range(start, end):
            assert (a * denominators[index] + b * numerators[index] - 1) % modulus == 0
        blocks.append((start, end, a, b))
    return blocks


def verify_separation(multiplier, denominators, numerators):
    size = denominators[-1]
    assert 0 < multiplier <= 2 * size
    denominator = (size, denominators[-2])
    numerator = (numerators[-1], numerators[-2])
    guess = (multiplier * numerators[-1]) // size
    # The change from the convergent value is smaller than 2/size.
    for nearest in range(guess - 2, guess + 4):
        delta = absolute(minus(times(multiplier, numerator), times(nearest, denominator)))
        assert sign(minus(times(5 * size, delta), denominator)) > 0


def run_case(caps):
    q, p = continuants(caps)
    depth = len(caps)
    size = q[-1]
    denominator = (q[-1], q[-2])
    numerator = (p[-1], p[-2])
    errors = [minus(times(qi, numerator), times(pi, denominator)) for qi, pi in zip(q, p)]
    assert all(sign(error) == (-1)**i for i, error in enumerate(errors))
    assert 2 * size + q[-2] > 2 * size

    if size <= 10_000:
        multipliers = range(1, 2 * size + 1)
    else:
        multipliers = (1, size - 1, size, size + q[-2], 2 * size)
    for multiplier in multipliers:
        verify_separation(multiplier, q, p)

    modular_blocks = {mod: phase_blocks(caps, q, p, mod) for mod in (2, 3, 5, 6)}
    endpoint_checks = phase_checks = 0
    for target in {size - 2, size - 3, size // 2}:
        if target < 0:
            continue
        if size <= 10_000:
            samples = range(target + 1)
        else:
            samples = sorted({*(target * i // 19 for i in range(20)), min(1, target)})
        for n in samples:
            digits = legal_digits(n, q, caps)
            complete = sum(a * pi for a, pi in zip(digits, p))
            lift = minus(times(n, numerator), times(complete, denominator))
            assert sign(plus(lift, numerator)) > 0
            assert sign(minus(minus(denominator, numerator), lift)) > 0
            for seam in (n + 1, target + 1 - n):
                verify_separation(seam, q, p)
                endpoint_checks += 1

            for cut in range(1, depth + 1):
                low_word = sum(a * qi for a, qi in zip(digits[:cut], q))
                bit = int(digits[cut - 1] != 0)
                endpoints = low_word - q[cut], low_word - q[cut - 1] - bit * q[cut]
                for label in endpoints:
                    assert -q[cut] <= label < 0
                    verify_separation(n - label, q, p)
                    endpoint_checks += 1

            for modulus, blocks in modular_blocks.items():
                value = sum(
                    digits[index] * (a * q[index] + b * p[index])
                    for start, end, a, b in blocks
                    for index in range(start, end)
                )
                assert (value - sum(digits)) % modulus == 0
                phase_checks += 1
    return len(multipliers), endpoint_checks, phase_checks


def clamped_targets(lower, upper, prior):
    if upper - lower <= 16:
        return range(lower, upper)
    candidates = {
        lower, lower + 1, lower + 2, (lower + upper) // 2, upper - 2, upper - 1,
        2 * prior - 1, 2 * prior, 2 * prior + 1,
    }
    return sorted(target for target in candidates if lower <= target < upper)


def run_clamped_cases(caps):
    targets = changed = digit_checks = endpoint_checks = 0
    for depth in range(1, len(caps) + 1):
        prefix = caps[:depth]
        q, p = continuants(prefix)
        prior = q[-2]
        for target in clamped_targets(max(2, prior), q[-1], prior):
            last_cap = min(prefix[-1], target // prior + 1)
            adjusted = (*prefix[:-1], last_cap)
            new_q, new_p = continuants(adjusted)
            assert new_q[:-1] == q[:-1] and new_p[:-1] == p[:-1]
            assert target < new_q[-1] <= 3 * target
            assert adjusted[:-1] == prefix[:-1]
            targets += 1
            changed += last_cap < prefix[-1]
            if target <= 24:
                samples = range(target + 1)
            else:
                samples = sorted({0, 1, target // 3, target // 2, target - 1, target})
            for n in samples:
                low = legal_digits(n, q, prefix)
                assert low == legal_digits(n, new_q, adjusted)
                if last_cap < prefix[-1]:
                    assert low[-1] < last_cap < prefix[-1]
                digit_checks += 1
                for seam in (n + 1, target + 1 - n):
                    verify_separation(seam, new_q, new_p)
                    endpoint_checks += 1
                for cut in range(1, depth + 1):
                    value = sum(a * qi for a, qi in zip(low[:cut], new_q))
                    bit = int(low[cut - 1] > 0)
                    for label in (
                        value - new_q[cut],
                        value - new_q[cut - 1] - bit * new_q[cut],
                    ):
                        assert -new_q[cut] <= label < 0
                        verify_separation(n - label, new_q, new_p)
                        endpoint_checks += 1
    return targets, changed, digit_checks, endpoint_checks


def main():
    cases = list(product((1, 2, 4, 8), repeat=4))
    cases += [(1, 2 * 10**24, 1, 2), (10**42 + 7, 1, 3, 1), (1, 1, 10**70 + 5, 1, 2, 5)]
    counts = [0, 0, 0]
    clamped = [0, 0, 0, 0]
    for caps in cases:
        for index, count in enumerate(run_case(caps)):
            counts[index] += count
        for index, count in enumerate(run_clamped_cases(caps)):
            clamped[index] += count
    print(f"{len(cases)} cap prefixes")
    print(f"{counts[0]} separation checks through twice the cutoff denominator")
    print(f"{counts[1]} cylinder and chart endpoint checks")
    print(f"{counts[2]} modular affine block checks")
    print(f"{clamped[0]} cutoff cases, including {clamped[1]} actual last-cap decreases")
    print(f"{clamped[2]} digit comparisons and {clamped[3]} endpoint checks after clamping")


if __name__ == "__main__":
    main()
