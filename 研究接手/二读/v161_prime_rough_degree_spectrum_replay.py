from collections import Counter, defaultdict
from itertools import product
from math import gcd
from pathlib import Path
from runpy import run_path


def support_tables(limit):
    helper = run_path(str(Path(__file__).with_name("v159_prime_high_anchor_replay.py")))
    divisors, is_prime, mobius = helper["arithmetic"](limit)
    primes = [[] for _ in range(limit + 1)]
    mangoldt_base = [0] * (limit + 1)
    for p in range(2, limit + 1):
        if is_prime[p]:
            for n in range(p, limit + 1, p):
                primes[n].append(p)
            for power in helper["prime_powers"](p, limit):
                mangoldt_base[power] = p
    return divisors, is_prime, mobius, primes, mangoldt_base


def formal_vaughan(divisors, mobius, mangoldt_base, u, v):
    labels = [Counter() for _ in divisors]
    for r in range(1, len(divisors)):
        for a in divisors[r]:
            b = r // a
            if a > u and b > v and mangoldt_base[b]:
                labels[r][mangoldt_base[b]] += mobius[a]
    return labels


def trimmed(counter):
    return {key: value for key, value in counter.items() if value}


def add_product(out, first, second, sign):
    for p, q in product(first, second):
        out[tuple(sorted((p, q)))] += sign


def covariance_matrix_replay(divisors, is_prime, mobius, primes, mangoldt_base):
    small_parameter_cases = ((1, 1, 3), (2, 3, 5), (4, 5, 7), (7, 11, 13))
    number_checks = 0
    matrix_checks = 0
    spectrum_checks = 0
    near_semiprimes = set()
    for u, v, b in small_parameter_cases:
        labels = formal_vaughan(divisors, mobius, mangoldt_base, u, v)
        for x in range(1, len(divisors), 2):
            if any(p <= b for p in primes[x]) or not mobius[x]:
                continue
            assert is_prime[x] == (len(primes[x]) == 1)
            remainder = Counter()
            for r in divisors[x]:
                remainder.update(labels[r])
            expected = {p: -1 for p in primes[x]} if len(primes[x]) >= 2 else {}
            assert trimmed(remainder) == expected
            number_checks += 1

        for D, n in ((8, 40), (16, 128), (32, 256), (64, 512), (128, 1920),
                     (128, 2048), (128, 2176), (128, 2304), (128, 2432)):
            classes = defaultdict(Counter)
            degree_terms = defaultdict(Counter)
            all_count, all_prime_count = Counter(), Counter()
            for x in range(1, n, 2):
                y = n - x
                if (not mobius[x] or not mobius[y] or not primes[x] or not primes[y]
                        or min(primes[x][0], primes[y][0]) <= b):
                    continue
                j, k = x // D, y // D
                assert j + k == n // D - 1
                sign = (-1) ** (j.bit_count() + k.bit_count())
                full_sign = (-1) ** (x.bit_count() + y.bit_count())
                assert full_sign == sign * (-1) ** ((D.bit_length() - 1) + 1)
                first, second = len(primes[x]), len(primes[y])
                add_product(all_count, primes[x], primes[y], sign)
                add_product(classes[first == 1, second == 1], primes[x], primes[y], sign)
                if first == 1:
                    add_product(all_prime_count, primes[x], primes[y], sign)
                add_product(degree_terms[first, second], primes[x], primes[y], sign)
                if first == second == 2 and gcd(x, y) == 1:
                    p, q = primes[x][0], primes[y][0]
                    if 4 * max(p, q) <= 5 * min(p, q):
                        near_semiprimes.add((n, x, y, p, q))
            pp = classes[True, True]
            cc = classes[False, False]
            mixed = classes[True, False]
            all_minus_two_mixed_plus_pp = Counter(all_count)
            all_minus_two_mixed_plus_pp.subtract(all_prime_count)
            all_minus_two_mixed_plus_pp.subtract(all_prime_count)
            all_minus_two_mixed_plus_pp.update(pp)
            assert trimmed(cc) == trimmed(all_minus_two_mixed_plus_pp)
            assert trimmed(mixed) == trimmed(classes[False, True])
            degrees = Counter()
            for (first, second), terms in degree_terms.items():
                if min(first, second) >= 2:
                    degrees.update(terms)
            assert trimmed(degrees) == trimmed(cc)
            matrix_checks += 1
            spectrum_checks += len(degree_terms)
    assert near_semiprimes
    return number_checks, matrix_checks, spectrum_checks, len(near_semiprimes), min(near_semiprimes)


def cofactor_progressions():
    params = (11, 13, 17, 19, 23, 29, 31)
    targets = tuple(range(768, 2561, 64))
    root_checks = 0
    actual_progressions = 0
    tested_positions = 0
    for n in targets:
        for p, q in product(params, repeat=2):
            if p == q:
                continue
            r0 = n * pow(p, -1, q) % q
            s0 = (n - p * r0) // q
            lower = (1 - r0 + q - 1) // q
            upper = (s0 - 1) // p
            via_progression = [(p * (r0 + q * k), q * (s0 - p * k))
                               for k in range(lower, upper + 1) if (r0 + q * k) % 2]
            direct = [(x, n - x) for x in range(1, n, 2) if x % p == (n - x) % q == 0]
            assert via_progression == direct
            tested_positions += len(direct)
            actual_progressions += 1
            for prime in (3, 5, 7, 11, 13):
                if prime in (p, q):
                    continue
                roots = {k for k in range(prime) if (r0 + q * k) * (s0 - p * k) % prime == 0}
                assert len(roots) == 1 + bool(n % prime)
                one_factor_roots = {r for r in range(prime) if r * (n - p * r) % prime == 0}
                assert len(one_factor_roots) == 1 + bool(n % prime)
                root_checks += 2
    return actual_progressions, tested_positions, root_checks


if __name__ == "__main__":
    tables = support_tables(2432)
    numbers, matrices, degrees, near, witness = covariance_matrix_replay(*tables)
    print(f"squarefree rough Vaughan identities: {numbers}")
    print(f"actual reflected matrices: {matrices}, nonempty degree blocks: {degrees}")
    print(f"distinct near-factor semiprime pairs: {near}, witness (N,x,y,p,q): {witness}")
    progressions, positions, roots = cofactor_progressions()
    print(f"CRT progressions: {progressions}, physical positions: {positions}, local root checks: {roots}")
