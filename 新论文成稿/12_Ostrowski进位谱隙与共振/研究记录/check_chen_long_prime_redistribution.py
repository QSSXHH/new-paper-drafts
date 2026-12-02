"""Check the rational scale margins in chen_long_prime_redistribution_section.tex."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations


def fraction(value):
    return Fraction(value)


def number(value):
    return f"{float(value):.7f}".rstrip("0").rstrip(".")


def subset_sums(weights):
    sums = {Fraction(0)}
    for weight in weights:
        sums |= {total + weight for total in sums}
    return sorted(sums)


def max_gap(sums):
    return max((right - left for left, right in zip(sums, sums[1:])), default=0)


def divisor_window(outer, centre):
    return outer + fraction(".002"), outer + fraction(".997") - 2 * centre


def union(intervals):
    result = []
    for start, finish in sorted(intervals):
        assert start <= finish
        if result and start <= result[-1][1]:
            result[-1] = result[-1][0], max(result[-1][1], finish)
        else:
            result.append((start, finish))
    return result


def covered(ranges, start, finish):
    return any(left <= start and finish <= right for left, right in ranges)


@dataclass(frozen=True)
class Scales:
    u: str
    low_end: str
    high_start: str
    full_square_start: str
    v: str
    second_vaughan: str
    modulus_bound: str

    def exact(self):
        return tuple(map(fraction, (
            self.u,
            self.low_end,
            self.high_start,
            self.full_square_start,
            self.v,
            self.second_vaughan,
            self.modulus_bound,
        )))


def check_true_rosser_word(q, small, half_width):
    assert all(left - right > 2 * half_width for left, right in zip(small, small[1:]))
    assert q - half_width > fraction(".295")
    assert fraction(".082") < q - half_width < q + half_width < fraction(".332")
    assert small[0] + half_width < fraction(".082")
    assert small[-1] - half_width > max(Fraction(19, 7500), Fraction(1, 38000))
    tests = []
    for depth in range(1, len(small) + 1, 2):
        centre = q + sum(small[: depth - 1]) + 3 * small[depth - 1]
        assert centre + (depth + 3) * half_width < fraction(".499")
        tests.append(number(centre))
    assert q + sum(small) - (len(small) + 1) * half_width > fraction(".333")
    assert q + small[0] - 2 * half_width > fraction(".3327")
    assert small[0] - half_width > (fraction(".499") - q + half_width) / 11
    return "/".join(tests)


def check_scales(q, small, half_width, scales):
    u, low_end, high_start, full_square_start, v, w, modulus_bound = scales.exact()
    zero, half, one = Fraction(0), Fraction(1, 2), Fraction(1)
    chi = fraction(".9996")
    epsilon = fraction(".0015")
    dyadic_error = fraction(".0002")
    centre = q + sum(small)
    max_power = centre + (len(small) + 1) * half_width
    assert (len(small) + 1) * half_width < dyadic_error
    assert max_power < modulus_bound
    assert u < low_end < high_start < full_square_start < v < (1 + chi) / 2
    assert fraction(".9995") * full_square_start > max_power
    assert high_start < chi / 3
    assert 3 * high_start - 2 * low_end + modulus_bound < one
    assert high_start - low_end < w < min(v, (one - high_start - modulus_bound) / 2)
    assert fraction(".002") - dyadic_error > epsilon
    assert chi - fraction(".997") - 3 * dyadic_error > epsilon
    type_one_first = u + v + modulus_bound
    type_one_second = high_start + 2 * w + modulus_bound
    assert max(type_one_first, type_one_second) < one
    new_short = min(low_end + w, (chi - high_start) / 2)
    assert new_short > high_start
    assert low_end < fraction(".2398") < fraction(".2402") < high_start
    assert fraction(".7602") / 2 + fraction(".2402") < fraction(".621")

    low_needed = (u - fraction(".0001"), low_end)
    high_needed = (high_start, half)
    if len(small) == 5:
        low_divisors = ((2,), (0,), (0, 2, 3), (0, 1, 2), tuple(range(5)))
        high_divisors = ((), (2, 3), (1, 3), (0, 1), tuple(range(4)))
        low = [sum((small[i] for i in item), zero) for item in low_divisors]
        high = [q + sum((small[i] for i in item), zero) for item in high_divisors]
        wanted = [(fraction(".022"), fraction(".227")), (fraction(".302"), fraction(".513"))]
    else:
        low = subset_sums(small)
        high = [q + total for total in subset_sums(small[:-1])]
        assert max_gap(low) == fraction(".013")
        assert max_gap(high) == fraction(".014")
        wanted = [(fraction(".002"), fraction(".214")), (fraction(".302"), fraction(".501"))]
    coverage = union(divisor_window(outer, centre) for outer in low + high)
    assert coverage == wanted, coverage
    assert covered(coverage, *low_needed) and covered(coverage, *high_needed)

    active_proper = 0
    for length in range(1, len(small)):
        for subset in combinations(small, length):
            beta = sum(subset)
            proper_centre = q + beta
            outer_low = subset_sums(subset)
            outer_high = [q + total for total in subset_sums(subset[:-1])]
            width = fraction(".995") - 2 * proper_centre
            assert max_gap(outer_low) <= width and max_gap(outer_high) <= width
            proper_coverage = union(
                divisor_window(outer, proper_centre) for outer in outer_low + outer_high
            )
            assert covered(proper_coverage, *low_needed), (subset, proper_coverage)
            assert covered(proper_coverage, *high_needed), (subset, proper_coverage)
            active_proper += 1
    assert active_proper == 2 ** len(small) - 2
    assert max(q + half_width, sum(small) + len(small) * half_width) < fraction(".301")

    tests = check_true_rosser_word(q, small, half_width)
    signed_coefficient = (-1) ** len(small)
    print(f"{number(centre)} centre; max modulus exponent {number(max_power)}")
    print(f"  Rosser tests {tests}; true sign {signed_coefficient:+d}")
    print(f"  Type I bounds {number(type_one_first)}, {number(type_one_second)}")
    print(f"  regrouped shortest-leg exponent at least {number(new_short)} before dyadic loss")
    print("  coverage " + " and ".join(
        f"[{number(start)}, {number(finish)}]" for start, finish in coverage
    ))
    print(f"  {active_proper} proper patterns with q and a small prime checked exactly")


if __name__ == "__main__":
    q = fraction(".300")
    small = tuple(map(fraction, (".060", ".057", ".020", ".019", ".014", ".013")))
    check_scales(
        q, small[:-1], fraction(".00003"),
        Scales(".055", ".225", ".304", ".4713", ".472", ".090", ".471"),
    )
    check_scales(
        q, small, fraction(".00002"),
        Scales(".030", ".210", ".304", ".4836", ".484", ".105", ".4832"),
    )
    print("All statements checked using Fraction arithmetic.")
