from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import factorial, gcd, prod


def subsets(primes):
    for length in range(len(primes) + 1):
        yield from combinations(primes, length)


def rosser_upper_weight(primes, level, initial_factor=1):
    prefix = initial_factor
    for index, prime in enumerate(primes):
        if index % 2 == 0 and prefix * prime**3 >= level:
            return 0
        prefix *= prime
    return (-1) ** len(primes)


def verify_even_prefix():
    q = 101
    prefix = (83, 79, 73, 71, 67, 61)
    k = q * prod(prefix)
    possible_tail = (37, 31, 23, 19, 17, 13, 11, 7, 5, 3, 2)
    levels = (125, 126, 1331, 25000, 1000000)
    patterns = tuple(subsets(possible_tail))
    for level in levels:
        assert rosser_upper_weight(prefix, k * level, q) == 1
        allowed = tuple(prime for prime in possible_tail if prime**3 < level)
        weights = {}
        for tail in patterns:
            original = rosser_upper_weight(prefix + tail, k * level, q)
            completed = 0
            if all(prime in allowed for prime in tail):
                completed = rosser_upper_weight(tail, level)
            assert completed == original
            weights[tail] = completed
        for dividing_primes in patterns:
            tail_value = sum(weights[word] for word in subsets(dividing_primes))
            passes_sieve = not any(prime in allowed for prime in dividing_primes)
            assert tail_value >= int(passes_sieve)
    print(f"Rosser continuation: {len(levels) * len(patterns)} exact coefficient checks")
    print(f"Rosser positivity: {len(levels) * len(patterns)} divisor patterns")


def verify_tilted_crt():
    cases = (
        (100, 19, 11, (2, 3, 5, 7, 11), (3, 7)),
        (84, 1, 13, (2, 3, 5, 7, 11, 13), (5, 11)),
        (98, 23, 15, (2, 3, 5, 7, 11, 13), (11, 13)),
        (100, 13, 11, (2, 3, 5), (3, 7)),
    )
    number_profiles = 0
    number_tuples = 0
    for target, r, k, left_primes, right_primes in cases:
        assert gcd(k, target * r) == 1
        assert all(gcd(prime, target * r * k) == 1 for prime in right_primes)
        period = prod(
            prime for prime in set(left_primes) | set(right_primes) if k % prime != 0
        )
        offset = target * pow(r, -1, k) % k
        residues = [offset + k * index for index in range(period)]
        profiles = Counter()
        left_counts = defaultdict(Counter)
        for m in residues:
            right = tuple((target - r * m) % prime == 0 for prime in right_primes)
            profiles[right] += 1
            for prime in left_primes:
                left_counts[right][prime] += int(m % prime == 0)

        pinned = tuple(prime for prime in left_primes if k % prime == 0)
        base_volume = prod(1 - Fraction(1, prime) for prime in left_primes)
        pinning_factor = prod(1 / (1 - Fraction(1, prime)) for prime in pinned)
        tilt_total = Fraction()
        assert len(profiles) == 2 ** len(right_primes)
        for profile, count in profiles.items():
            right_events = dict(zip(right_primes, profile))
            conditional_volume = Fraction(1)
            for prime in left_primes:
                if prime in pinned or right_events.get(prime):
                    expected = Fraction()
                elif prime in right_events:
                    expected = Fraction(1, prime - 1)
                else:
                    expected = Fraction(1, prime)
                observed = Fraction(left_counts[profile][prime], count)
                assert observed == expected
                conditional_volume *= 1 - observed

            expected_tilt = Fraction(1)
            for prime, event in right_events.items():
                probability = Fraction(1, prime - int(prime in left_primes))
                expected_tilt *= probability if event else 1 - probability
            observed_tilt = Fraction(count, period) * conditional_volume
            observed_tilt /= base_volume * pinning_factor
            assert observed_tilt == expected_tilt
            tilt_total += observed_tilt
            number_profiles += 1
        assert tilt_total == 1

        for left_divisor, right_divisor in (
            (prod(left), prod(right))
            for left in subsets(left_primes)
            for right in subsets(right_primes)
        ):
            count = sum(
                m % left_divisor == 0 and (target - r * m) % right_divisor == 0
                for m in residues
            )
            compatible = gcd(left_divisor, k * right_divisor) == 1
            expected = Fraction(1, left_divisor * right_divisor) if compatible else 0
            assert Fraction(count, period) == expected
            number_tuples += 1
    print(f"CRT conditional density and tilt: {number_profiles} exact profiles")
    print(f"CRT divisor compatibility and density: {number_tuples} exact tuples")


def log_interval(value, terms=32):
    ratio = (value - 1) / (value + 1)
    lower = 2 * sum(ratio ** (2 * j + 1) / (2 * j + 1) for j in range(terms))
    upper = lower + 2 * ratio ** (2 * terms + 1) / ((2 * terms + 1) * (1 - ratio**2))
    return lower, upper


def verify_budgets():
    log_upper_bounds = (
        (Fraction(55, 42), Fraction(".270")),
        (Fraction(21, 19), Fraction(".101")),
        (Fraction(50, 27), Fraction(".617")),
        (Fraction(25, 14), Fraction(".580")),
        (Fraction(46, 30), Fraction(".4275")),
        (Fraction(42, 32), Fraction(".272")),
    )
    for argument, upper_bound in log_upper_bounds:
        assert log_interval(argument)[1] < upper_bound
    # Euler's constant is smaller than H_5 - log(5).
    assert sum(Fraction(1, j) for j in range(1, 6)) < log_interval(Fraction(10))[0]
    print("Logarithms and exp(Euler constant) < 2: rational certificates")

    theta = Fraction(".560")
    gamma = Fraction(".108")
    prime_sieve = Fraction(".438")
    factor_sieve = Fraction(".228")
    fibonacci_sieve = Fraction(".020")
    assert theta + prime_sieve == Fraction(".998")
    assert theta + factor_sieve + Fraction(".21") == Fraction(".998")
    assert theta + fibonacci_sieve == Fraction(".580") < Fraction(25, 43)
    assert (theta - Fraction(".499")) / 3 < Fraction(".027")
    assert (theta - Fraction(".530")) / 3 == Fraction(".010")
    assert prime_sieve / 3 == Fraction(".146")
    assert factor_sieve / 3 == Fraction(".076")
    original_q = Fraction(".296")
    original_small = tuple(map(Fraction, (".039", ".038", ".037", ".036", ".035", ".034")))
    assert Fraction(".253") < original_q < Fraction(".330")
    for index in (0, 2, 4):
        assert original_q + sum(original_small[:index]) + 3 * original_small[index] < theta
    assert original_q + sum(original_small) == Fraction(".515")
    assert all(Fraction(".032") < prime < Fraction(".042") for prime in original_small)
    print("Original six-prime cell: exact exponent and strict support checks")

    def bounds(log_prime_band, sieve_level=prime_sieve):
        harmonic = Fraction(".270") * log_prime_band**6 / factorial(6)
        common = 4 * gamma * harmonic / Fraction(".030")
        return (
            (2 / sieve_level - 1) * common,
            common / sieve_level,
            Fraction(".101") * common / factor_sieve,
        )

    wide_zero, _, wide_factor = bounds(Fraction(".617"))
    assert wide_zero < Fraction(".001063")
    assert wide_zero / 2 < Fraction(".0005315")
    assert wide_factor < Fraction(".000132")
    strict_zero, _, strict_factor = bounds(Fraction(".580"))
    assert strict_zero < Fraction(".000734")
    assert strict_factor < Fraction(".000092")
    narrow_zero, narrow_center, _ = bounds(Fraction(".4275"))
    assert narrow_zero < Fraction(".000118")
    assert narrow_center < Fraction(".000076")
    fibonacci_zero, fibonacci_center, _ = bounds(Fraction(".272"), fibonacci_sieve)
    assert fibonacci_zero < Fraction(".000217")
    assert fibonacci_zero / 2 < Fraction(".0001085")
    assert fibonacci_center < Fraction(".000110")
    print(f"Wide family, direct zero phase: {float(wide_zero):.12f}")
    print(f"Wide family, selected prime class as a half-weight: {float(wide_zero / 2):.12f}")
    print(f"Wide family, centered least-factor band [.19,.21]: {float(wide_factor):.12f}")
    print(
        f"Strict family, zero phase / centered factor band: "
        f"{float(strict_zero):.12f} / {float(strict_factor):.12f}"
    )
    print(
        f"Narrow family, zero phase / all rough factors: "
        f"{float(narrow_zero):.12f} / {float(narrow_center):.12f}"
    )
    print(
        f"Fibonacci family, direct selected class / all rough factors: "
        f"{float(fibonacci_zero / 2):.12f} / {float(fibonacci_center):.12f}"
    )
    assert Fraction(".002") - Fraction(".00107") == Fraction(".00093")
    assert Fraction(".00018577") - Fraction(".000133") == Fraction(".00005277")
    assert Fraction(".00018577") - Fraction(".000076") == Fraction(".00010977")
    assert Fraction(".002") - Fraction(".000217") == Fraction(".001783")


if __name__ == "__main__":
    verify_even_prefix()
    verify_tilted_crt()
    verify_budgets()
