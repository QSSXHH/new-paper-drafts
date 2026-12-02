"""Verify the first-crossing identities and the exact model budgets."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, prod
from pathlib import Path
import sys


sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "计算机检验"))
from recalculate_chen_levels import log_bounds
from recalculate_chen_zero_phase import LinearSieveBounds, normalized_f


GAMMA = Q(".108")
LEVEL = Q(".560")
THRESHOLD = Q(".499")
EARLY_STOP = (3 * THRESHOLD - LEVEL) / 2
START = 3 * EARLY_STOP - 2 * LEVEL


def subsets(primes):
    for length in range(len(primes) + 1):
        yield from combinations(primes, length)


def coefficient(word, level, base, tested_parity=1):
    prefix = base
    for index, prime in enumerate(word, 1):
        if index % 2 == tested_parity and prefix * prime**3 >= level:
            return 0
        prefix *= prime
    return (-1) ** len(word)


def first_crossing(word, q, threshold):
    k = q
    for index, prime in enumerate(word, 1):
        k *= prime
        if k > threshold:
            return word[:index]
    return None


def even_stop(word, q, z, level, threshold):
    k = q
    for index in range(len(word) + 1):
        if index % 2 == 0:
            last = word[index - 1] if index else z
            next_crossing = last * k > threshold and level * k**2 > threshold**3
            if k > threshold or next_crossing:
                return word[:index]
        if index < len(word):
            k *= word[index]
    return None


def upper_tail(base, cap, primes, level):
    allowed = tuple(p for p in primes if p < cap and base * p**3 < level)
    values = {}
    for word in subsets(allowed):
        value = coefficient(word, level, base)
        if value:
            values[word] = value
    for pattern in subsets(allowed):
        value = sum(values.get(word, 0) for word in subsets(pattern))
        assert value >= int(not pattern)
    return values


def verify_crossing_identities():
    q = 101
    z = 41
    primes = (37, 31, 29, 23, 19, 17, 13, 11, 7, 5, 3, 2)
    words = tuple(subsets(primes))
    cases = (
        (q * 11**3, q * 11),
        (5_000_000, 500_000),
        (5_000_000, 1_000_000),
        (50_000_000, 3_000_000),
        (500_000_000, 60_000_000),
        (1_234_567_890, 46_789_007),
        (999_999, 100_000),
    )
    roots_by_parity = Counter()
    high_terms = 0
    stored_cones = 0
    for level, threshold in cases:
        legal = {}
        for word in words:
            value = coefficient(word, level, q)
            if value:
                assert q * prod(word) < level
                legal[word] = value
        high = {
            word: value for word, value in legal.items() if q * prod(word) > threshold
        }
        roots = {first_crossing(word, q, threshold) for word in high}
        assert None not in roots
        crossing_assembly = {}
        for root in roots:
            k = q * prod(root)
            parity = len(root) % 2
            roots_by_parity[parity] += 1
            if not parity:
                values = upper_tail(k, root[-1], primes, level)
            else:
                assert k**3 < level * threshold**2
                assert k * root[-1] ** 2 < level
                allowed = tuple(p for p in primes if p < root[-1])
                children = {(): -1}
                for prime in allowed:
                    for tail, value in upper_tail(k * prime, prime, primes, level).items():
                        children[(prime,) + tail] = value
                values = {}
                for tail in subsets(allowed):
                    lower_value = coefficient(tail, level, k, tested_parity=0)
                    if lower_value:
                        values[tail] = -lower_value
                assert children == values
                for pattern in subsets(allowed):
                    lower_value = -sum(values.get(word, 0) for word in subsets(pattern))
                    assert lower_value <= int(not pattern)
            for tail, value in values.items():
                assert root + tail not in crossing_assembly
                crossing_assembly[root + tail] = value
        assert crossing_assembly == high

        stops = {word for word in legal if even_stop(word, q, z, level, threshold) == word}
        complete = {}
        for root in stops:
            k = q * prod(root)
            cap = root[-1] if root else z
            for tail, value in upper_tail(k, cap, primes, level).items():
                word = root + tail
                assert word not in complete and legal.get(word) == value
                complete[word] = value
        assert {word: value for word, value in complete.items() if q * prod(word) > threshold} == high
        stored_cones += len(stops)
        high_terms += len(high)
    print(f"Finite Rosser trees: {len(cases)} cases, {high_terms} exact high coefficients")
    print(f"First-crossing roots: {roots_by_parity[0]} even, {roots_by_parity[1]} odd")
    print(f"Completed even cover: {stored_cones} disjoint cones, low terms accounted for")


def verify_actual_cells():
    assert EARLY_STOP == Q(".4685") and START == Q(".2855")
    assert (LEVEL + 2 * THRESHOLD) / 3 == Q(779, 1500)
    assert (LEVEL - THRESHOLD) / 2 == Q(".0305")
    q_center, *centers = map(Q, (".324", ".078", ".077", ".026"))
    radius = Q(".0001")
    for u, x1, x2, x3 in product(
        *((center - radius, center + radius) for center in [q_center, *centers])
    ):
        assert GAMMA > x1 > x2 > x3
        assert u + 3 * x1 < LEVEL
        k2, k3 = u + x1 + x2, u + x1 + x2 + x3
        assert k2 < THRESHOLD < Q(".5") < k3
        assert k2 + 3 * x3 < LEVEL
        assert Q("2.09") < (LEVEL - k3) / x3 < Q("2.14")
    u, x1, x2, x3 = map(Q, (".296", ".0879", ".0878", ".0285"))
    assert Q(".2955") < u < Q(".2965")
    assert GAMMA > x1 > x2 > x3
    assert u + 3 * x1 == Q(".5597") < LEVEL
    k2 = u + x1 + x2
    assert EARLY_STOP < k2 < THRESHOLD
    assert k2 + 3 * x3 == Q(".5572") < LEVEL
    assert k2 + x3 == Q(".5002") > Q(".5")
    print("Odd cells at .324 and .296: exact support, strict crossing and local cutoff")


def verify_euler_bound():
    # Euler's constant is below H_200 - log(200). Bound log(2500/7) below.
    log_lower = 7 * log_bounds(Q(2), terms=24)[0]
    log_lower += log_bounds(Q(2500, 7 * 128), terms=24)[0]
    assert sum(Q(1, j) for j in range(1, 201)) < log_lower
    print("Euler constant: rational proof of 2 exp(gamma_E) < 25/7")


def verify_cover_obstruction():
    end = Q(".330")
    maximum_x = (LEVEL - START) / 3
    maximum_tail = (LEVEL - THRESHOLD) / 2
    assert maximum_x == Q(".0915")
    parent_pdf_lower = (end - START) ** 2 / (36 * maximum_x**2)
    assert GAMMA / maximum_tail * parent_pdf_lower < Q(".024") < 1
    harmonic_lower = (end - START) ** 3 / (108 * end * maximum_x**2)
    mass_lower = GAMMA / maximum_tail * harmonic_lower
    assert mass_lower > Q(".0010457")
    charge_lower = (Q(2) / (1 - LEVEL) - 1) * mass_lower
    assert charge_lower > Q(".0037076")
    print(f"Complete-cover harmonic lower bound: {float(harmonic_lower):.12f}")
    print(f"Complete-cover model mass lower bound: {float(mass_lower):.12f}")
    print(f"Complete-cover half-charge lower bound: {float(charge_lower / 2):.12f}")

    sieve = LinearSieveBounds()
    old_lower, _ = normalized_f(sieve, Q(".499") / GAMMA)
    _, new_upper = normalized_f(sieve, Q(".556") / GAMMA)
    gain_upper = new_upper - old_lower
    assert gain_upper < Q(".001006585")
    reciprocal_increase_lower = Q(0)
    for j in range(230, 252):
        left, right = Q(j, 1000), Q(j + 1, 1000)
        cell_level = 1 - (Q(7, 32) + 3 * right) / 2 - Q(".00025")
        assert 1 < (cell_level - right) / GAMMA
        assert (cell_level - left) / GAMMA <= 3
        reciprocal_increase_lower += GAMMA * (LEVEL - cell_level) * (right - left) / (
            2 * right * (cell_level - left) * (LEVEL - left)
        )
    assert reciprocal_increase_lower > Q(".001736845")
    old_extra_width = LEVEL - 3 * GAMMA - Q(".230")
    correction = old_extra_width**3 / (72 * Q(".230") * GAMMA**2)
    assert old_extra_width == Q(".006") and correction < Q(".00000112")
    bracket_upper = Q(25, 7) * (
        Q(".00117908") + gain_upper - reciprocal_increase_lower + correction
    )
    assert bracket_upper < Q(".001607") < charge_lower / 2
    print(f"Current .252 model bracket upper bound: {float(bracket_upper):.12f}")


def charge_bound(left, right, rho):
    minimum_x = (LEVEL + START - 2 * right) / 3
    maximum_k = (2 * LEVEL + right) / 3
    harmonic = ((right - START) ** 3 - (left - START) ** 3) / (
        108 * left * minimum_x**2
    )
    return (2 / rho - 1) * Q(25, 7) * GAMMA / (LEVEL - maximum_k) * harmonic


def verify_paid_groups():
    fibonacci_rho, full_rho = Q(".020"), Q(".438")
    assert LEVEL + fibonacci_rho == Q(".580") < Q(25, 43)
    assert LEVEL + full_rho == Q(".998") < 1
    assert (LEVEL + START - 2 * Q(".330")) / 3 > Q(".050")
    tests = (
        (".2955", ".2965", fibonacci_rho, ".000637"),
        (".2855", ".2925", fibonacci_rho, ".000632"),
        (".2855", ".308", full_rho, ".001034"),
    )
    for left, right, rho, bound in tests:
        charge = charge_bound(Q(left), Q(right), rho)
        assert charge < Q(bound)
        print(f"Depth-two parents [{left},{right}], rho {float(rho):.3f}: {float(charge):.12f}")

    assert log_bounds(Q(55, 42), terms=24)[1] < Q(".270")
    for rho, ratio, log_cutoff, bound in (
        (fibonacci_rho, Q(42, 32), Q(".272"), Q(".000194")),
        (full_rho, Q(50, 27), Q(".617"), Q(".000949")),
    ):
        assert log_bounds(ratio, terms=24)[1] < log_cutoff
        harmonic = Q(".270") * log_cutoff**6 / factorial(6)
        charge = (2 / rho - 1) * Q(25, 7) * GAMMA / Q(".030") * harmonic
        assert charge < bound
        print(f"Previously selected six-prime family, rho {float(rho):.3f}: {float(charge):.12f}")
    assert Q(".000637") + Q(".000194") == Q(".000831") < Q(".001")
    assert Q(".000831") + Q(".000632") == Q(".001463") < Q(".002")
    assert Q(".001034") + Q(".000949") == Q(".001983") < Q(".002")
    print("Combined one-sided budgets: .000831, .001463 and .001983")


if __name__ == "__main__":
    verify_crossing_identities()
    verify_actual_cells()
    verify_euler_bound()
    verify_cover_obstruction()
    verify_paid_groups()
