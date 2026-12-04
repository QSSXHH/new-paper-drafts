"""Exact checks for the linear-cap midblock transfer."""

from fractions import Fraction


def distance_numerator(numerator, denominator):
    residue = numerator % denominator
    return min(residue, denominator - residue)


def check_driving_caps():
    comparisons = 0
    min_driving_fraction = Fraction(1)
    for length in (16, 17, 30, 63, 64, 127, 175):
        for modulus in range(2, 65):
            for frequency in range(1, modulus // 2 + 1):
                if 4 * length * frequency <= modulus:
                    lag = length // 2
                elif 16 * frequency < modulus:
                    lag = (modulus + 16 * frequency - 1) // (16 * frequency)
                else:
                    lag = 1
                threshold_scaled = min(length * frequency, modulus)
                assert 1 <= lag <= length // 2
                assert 16 * distance_numerator(lag * frequency, modulus) >= threshold_scaled
                for start in (2, 29, 123):
                    driving = [
                        cap
                        for cap in range(start, start + length)
                        if 32 * distance_numerator(cap * frequency, modulus)
                        >= threshold_scaled
                    ]
                    assert 4 * len(driving) >= length
                    largest_class = max(
                        sum(cap % 7 == r for cap in driving) for r in range(7)
                    )
                    assert 28 * largest_class >= length
                    min_driving_fraction = min(
                        min_driving_fraction, Fraction(len(driving), length)
                    )
                    comparisons += 1
    return comparisons, min_driving_fraction


def denominators_and_caps(last_depth):
    caps = tuple(range(2, last_depth + 2))
    denominators = [1]
    previous = 0
    for cap in caps:
        next_denominator = cap * denominators[-1] + previous
        previous = denominators[-1]
        denominators.append(next_denominator)
    return denominators, caps


def check_conditional_blocks():
    denominators, caps = denominators_and_caps(214)
    for first in range(8, 208):
        reset = first + 6
        reset_probability = Fraction(
            caps[reset] * denominators[reset], denominators[reset + 1]
        )
        assert reset_probability >= Fraction(1, 2)
        middle_probability = Fraction(1)
        for index in range(first, reset):
            cap = caps[index]
            first_moderate = (cap + 7) // 8
            last_moderate = 7 * cap // 8
            assert 0 < first_moderate <= last_moderate < cap
            moderate_count = last_moderate - first_moderate + 1
            probability = Fraction(
                moderate_count * denominators[index], denominators[index + 1]
            )
            assert probability >= Fraction(1, 3)
            middle_probability *= probability
        for reset_is_forced in (False, True):
            probability = middle_probability
            if not reset_is_forced:
                probability *= reset_probability
            assert probability >= Fraction(1, 2 * 3**6)
    return 400


def check_horizon():
    denominators, _ = denominators_and_caps(12 * 300)
    for depth in range(20, 301):
        assert denominators[12 * depth] > denominators[depth] ** 10
        assert denominators[depth] < (depth + 2) * denominators[depth - 1]
    return 281


def check_exponent_slacks():
    s = Fraction(1, 10**10)
    epsilon = Fraction(1, 10**6)
    angle = Fraction(1, 10**5 * 1280)
    unit = Fraction("0.33199") * Fraction("0.00019") / 100000
    terminal = 6 * s
    slacks = {
        "angular after conservative two scales": angle - 2 * s,
        "unrestricted removal per piece": epsilon - s,
        "auxiliary prime size": 1 - s - epsilon,
        "repeated rough factors": Fraction("0.082") - epsilon - s,
        "short switched factors": 1 - Fraction("0.498") / 3 - epsilon - s,
        "earliest unit terminal": unit - terminal,
        "earliest nested terminal": Fraction("0.00008") / 100000 - terminal,
        "cutoff gain over retained piece": 2 * s - s,
    }
    assert min(slacks.values()) > 0
    return slacks


if __name__ == "__main__":
    comparisons, minimum = check_driving_caps()
    print(f"Exact driver comparisons: {comparisons}, minimum observed fraction {minimum}")
    print(f"Exact conditional seven-place probabilities: {check_conditional_blocks()}, all at least 1/1458")
    print(f"Exact finite-horizon and shell checks: {check_horizon()}")
    for name, slack in check_exponent_slacks().items():
        print(f"{name}: {slack}")
    print("PASS")
