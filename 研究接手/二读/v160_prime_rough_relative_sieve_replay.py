from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, lcm, prod
from pathlib import Path
from runpy import run_path


def truncation(primes, cutoff):
    return {
        tuple(selected): (-1) ** j
        for j in range(cutoff + 1)
        for selected in combinations(primes, j)
    }


def merge(table1, table2):
    assert set(p for subset in table1 for p in subset).isdisjoint(
        p for subset in table2 for p in subset
    )
    return {
        tuple(sorted(s + t)): c * d
        for s, c in table1.items()
        for t, d in table2.items()
    }


def multiply(tables):
    result = {(): 1}
    for table in tables:
        result = merge(result, table)
    return result


def ceil_fraction(value):
    return -(-value.numerator // value.denominator)


def build_majorant(low, groups, degrees, length_cost, budget, fraction):
    low_part = truncation(low, 2)
    upper_parts = [truncation(group, 2 * k) for group, k in zip(groups, degrees)]
    base = 8 ** ceil_fraction(1 / fraction)
    min_degrees = [ceil_fraction(fraction * (2 * k + 1)) for k in degrees]
    degrees_or_zero = [[0, *range(m, len(group) + 1)] for m, group in zip(min_degrees, groups)]
    majorant = defaultdict(int)
    profiles = []
    for profile in product(*degrees_or_zero):
        if not any(profile) or sum(s * a for s, a in zip(profile, length_cost)) > budget:
            continue
        profiles.append(profile)
        factors = [low_part]
        for group, s, upper in zip(groups, profile, upper_parts):
            factors.append({key: base ** s for key in combinations(group, s)} if s else upper)
        for selected, coefficient in multiply(factors).items():
            majorant[selected] += coefficient
    return multiply([low_part, *upper_parts]), majorant, profiles, base


def evaluate(table, forbidden):
    return sum(c for subset, c in table.items() if forbidden.issuperset(subset))


def odd_crt_count(n, primes):
    residues = [1]
    modulus = 2
    for p in primes:
        inverse = pow(modulus, -1, p)
        residues = [a + modulus * ((b - a) * inverse % p)
                    for a in residues for b in {0, n % p}]
        modulus *= p
    return sum(max(0, (n - 1 - a) // modulus + 1) for a in residues)


def verify_sieve():
    low = (3, 5, 7)
    groups = [(31, 37, 41, 43), (11, 13, 17, 19, 23)]
    degrees = (1, 1)
    length_cost = (6, 5)
    budget = 15
    fraction = Fraction(1, 4)
    upper, majorant, profiles, base = build_majorant(
        low, groups, degrees, length_cost, budget, fraction
    )
    profile_cases = 0
    budget_rejections = 0
    for occupancies in product(*(range(len(band) + 1) for band in groups)):
        u = prod(sum((-1) ** j * comb(k, j) for j in range(3)) for k in occupancies)
        actual_rough = int(not any(occupancies))
        if u == actual_rough:
            continue
        assert all(k == 0 or k >= 3 for k in occupancies)
        selected = tuple(ceil_fraction(fraction * k) if k else 0 for k in occupancies)
        if sum(s * a for s, a in zip(selected, length_cost)) > budget:
            assert selected not in profiles
            budget_rejections += 1
            continue
        assert selected in profiles
        sample = {p for group, k in zip(groups, occupancies) for p in group[:k]}
        assert 4 ** sum(occupancies) * (u - actual_rough) <= 8 ** sum(occupancies)
        assert 8 ** sum(occupancies) <= evaluate(majorant, sample)
        assert base ** sum(selected) >= 8 ** sum(occupancies)
        profile_cases += 1

    tested_pairs = 0
    endpoint_comparisons = 0
    all_primes = low + sum((tuple(group) for group in groups), ())
    for n in (128, 192, 256, 420, 840, 1260, 1600, 2112):
        high_terms = 0
        upper_count = 0
        for x in range(1, n, 2):
            forbidden = {p for p in all_primes if x % p == 0 or (n - x) % p == 0}
            upper_value = evaluate(upper, forbidden)
            majorant_value = evaluate(majorant, forbidden)
            assert upper_value >= int(not forbidden) and majorant_value >= 0
            high_terms += majorant_value
            upper_count += upper_value
            tested_pairs += 1
        for table, direct in ((upper, upper_count), (majorant, high_terms)):
            count = sum(c * odd_crt_count(n, subset) for subset, c in table.items())
            model = sum(
                c * prod(Fraction(1 + bool(n % p), p) for p in subset)
                for subset, c in table.items()
            )
            endpoint_bound = sum(abs(c) * 2 ** len(subset) for subset, c in table.items())
            assert count == direct
            assert abs(count - n // 2 * model) <= endpoint_bound
            endpoint_comparisons += 1
    assert budget_rejections and profile_cases and profiles
    return profile_cases, budget_rejections, tested_pairs, endpoint_comparisons


def verify_factor_switch():
    helper = run_path(str(Path(__file__).with_name("v159_prime_high_anchor_replay.py")))
    divisors, is_prime, mobius = helper["arithmetic"](256)
    u, v, cut = 2, 3, 19
    log_weight = [0] * len(divisors)
    prime_weight = [0] * len(divisors)
    for p in range(2, len(divisors)):
        if is_prime[p]:
            prime_weight[p] = p
            for b in helper["prime_powers"](p, len(divisors) - 1):
                log_weight[b] = p
    count = 0
    for weight in (prime_weight, log_weight):
        def limited_b(b):
            return (-1) ** b * weight[b] if v < b <= cut else 0

        for x in range(1, len(divisors)):
            exact = sum(
                mobius[a] * limited_b(b)
                for r in divisors[x] for a in divisors[r] if a > u
                for b in (r // a,)
            )
            switched = limited_b(x) - sum(
                mobius[a] * limited_b(b)
                for a in divisors[x] if a <= u for b in divisors[x // a]
            )
            assert exact == switched
            count += 1
    for x in range(1, len(divisors)):
        def limited_mobius(a):
            return (-1) ** a * mobius[a] if u < a <= cut else 0

        exact = sum(
            limited_mobius(a) * log_weight[b]
            for r in divisors[x] for a in divisors[r] for b in (r // a,) if b > v
        )
        switched = sum(
            limited_mobius(a) * (
                sum(log_weight[b] for b in divisors[x // a])
                - sum(log_weight[b] for b in divisors[x // a] if b <= v)
            )
            for a in divisors[x]
        )
        assert exact == switched
        count += 1
    return count


def verify_top_labels():
    tested = 0
    witness = None
    for n, w in ((256, 3), (256, 5), (400, 7), (512, 7)):
        xscale = n // 2
        helper = run_path(str(Path(__file__).with_name("v159_prime_high_anchor_replay.py")))
        divisors, is_prime, mobius = helper["arithmetic"](n)
        for x in range(1, n, 2):
            y = n - x
            if any(p <= w and is_prime[p] for p in divisors[x] + divisors[y]):
                continue
            top = [(r, s) for r, s in product(divisors[x], divisors[y])
                   if w * lcm(r, s) > xscale ** 2]
            expected = [(x, y)] if gcd(x, y) == 1 and w * x * y > xscale ** 2 else []
            assert top == expected
            if expected and mobius[x] and mobius[y] and x == 35 and y == 221:
                witness = n, x, y, x * y
            tested += 1
    assert witness
    return tested, witness


if __name__ == "__main__":
    profiles, outside, pairs, endpoints = verify_sieve()
    print(f"weighted profile comparisons: {profiles}, rejected by budget: {outside}")
    print(f"direct two-argument evaluations: {pairs}, exact CRT count checks: {endpoints}")
    print(f"actual internal-factor switching equations: {verify_factor_switch()}")
    tested, example = verify_top_labels()
    print(f"rough top-label pairs: {tested}, witness (N,x,y,modulus): {example}")
