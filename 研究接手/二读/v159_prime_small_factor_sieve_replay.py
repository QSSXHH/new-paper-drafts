"""Integer replay for the joint masks and the sifted high divisor tail."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, lcm, prod


def arithmetic(limit, u, v):
    divisors = [[] for _ in range(limit + 1)]
    for d in range(1, limit + 1):
        for m in range(d, limit + 1, d):
            divisors[m].append(d)
    primes = [m for m in range(2, limit + 1) if len(divisors[m]) == 2]

    # Integer prime-power weights keep the convolution identity exact.
    mangoldt = [0] * (limit + 1)
    for prime in primes:
        power = prime
        while power <= limit:
            mangoldt[power] = prime
            power *= prime
    logarithm = [sum(mangoldt[d] for d in row) for row in divisors]

    mobius = [1] * (limit + 1)
    for prime in primes:
        for m in range(prime, limit + 1, prime):
            mobius[m] *= -1
        for m in range(prime * prime, limit + 1, prime * prime):
            mobius[m] = 0

    rho = [
        sum(mobius[a] * mangoldt[m // a]
            for a in row if a > u and m // a > v)
        for m, row in enumerate(divisors)
    ]
    correction = [
        sum(mobius[a] * (
            logarithm[m // a]
            - sum(mangoldt[b] for b in divisors[m // a] if b <= v)
        ) for a in row if a <= u)
        for m, row in enumerate(divisors)
    ]
    remainder = [sum(rho[r] for r in row) for row in divisors]
    for m in range(1, limit + 1):
        assert mangoldt[m] == correction[m] + remainder[m] + (
            mangoldt[m] if m <= v else 0
        )
    return divisors, mangoldt, rho, correction, remainder


def reflected_sign(p, q, modulus):
    upper = p // modulus, q // modulus
    sign = (-1) ** sum(value.bit_count() for value in upper)
    low_sign = (-1) ** (modulus.bit_length())
    assert sign * low_sign == (-1) ** (p.bit_count() + q.bit_count())
    return sign


def mask_replay(n, modulus, arithmetic_data, v):
    divisors, mangoldt, rho, correction, remainder = arithmetic_data
    signed_inputs = [
        (p, n - p, reflected_sign(p, n - p, modulus))
        for p in range(1, n, 2)
    ]
    anchor_list = [r for r in range(1, n) if rho[r]]
    masks = [(3, 1), (1, 5), (3, 3), (5, 9), (9, 7), (2, 3)]
    count = 0
    above_target_witnesses = 0

    for d, e in masks:
        sublist = [(p, q, sign) for p, q, sign in signed_inputs
                   if p % d == 0 and q % e == 0]
        full = sum(sign * remainder[p] * remainder[q] for p, q, sign in sublist)
        if d > 1:
            correction_leg = sum(
                sign * (mangoldt[p] - (mangoldt[p] if p <= v else 0)
                        - correction[p]) * remainder[q]
                for p, q, sign in sublist
            )
        else:
            correction_leg = sum(
                sign * remainder[p] * (mangoldt[q]
                                       - (mangoldt[q] if q <= v else 0)
                                       - correction[q])
                for p, q, sign in sublist
            )
        assert full == correction_leg

        for cutoff in (0, n // 4, n // 2, n):
            low = high = 0
            for p, q, sign in sublist:
                for r, s in product(divisors[p], divisors[q]):
                    if not rho[r] or not rho[s]:
                        continue
                    term = sign * rho[r] * rho[s]
                    if lcm(r, s) <= cutoff:
                        low += term
                    else:
                        high += term
                        above_target_witnesses += lcm(r, s) > n

            grouped = Counter()
            short_anchors = [r for r in anchor_list if r <= cutoff]
            for r, s in product(short_anchors, repeat=2):
                if lcm(r, s) > cutoff:
                    continue
                first, second = lcm(r, d), lcm(s, e)
                if first >= n or second >= n:
                    continue
                assert lcm(first, second) <= d * e * cutoff
                grouped[first, second] += rho[r] * rho[s]

            # Sum the actual target progression from the merged labels.
            merged = 0
            for (first, second), coefficient in grouped.items():
                for p in range(first, n, first):
                    q = n - p
                    if p % 2 and q % second == 0:
                        merged += coefficient * reflected_sign(p, q, modulus)
            assert low == merged and full == merged + high
            count += 1
    return count, above_target_witnesses


def sieve_replay(n, primes):
    euler_classes = {
        prime: {0, n % prime} for prime in primes
    }
    counts = {
        group: sum(all(p % prime in euler_classes[prime] for prime in group)
                   for p in range(1, n, 2))
        for j in range(1, len(primes) + 1)
        for group in combinations(primes, j)
    }
    for group, count in counts.items():
        modulus = prod(group)
        classes = prod(len(euler_classes[prime]) for prime in group)
        assert abs(2 * modulus * count - n * classes) <= 2 * modulus * classes

    point_sets = {
        p: {prime for prime in primes if p % prime in euler_classes[prime]}
        for p in range(1, n, 2)
    }
    all_square_counts = 0
    for k in range(1, len(primes) + 1):
        masks = Counter()
        for j in range(1, k):
            for group in combinations(primes, j):
                for assignments in product(range(3), repeat=j):
                    d = prod(prime for prime, choice in zip(group, assignments)
                             if choice != 1)
                    e = prod(prime for prime, choice in zip(group, assignments)
                             if choice != 0)
                    assert (d, e) not in masks
                    minus = assignments.count(2)
                    masks[d, e] = (-1) ** (j + 1 + minus)

        for p, factors in point_sets.items():
            q = n - p
            direct = sum((-1) ** (j + 1) * comb(len(factors), j)
                         for j in range(1, k))
            masked = sum(coefficient for (d, e), coefficient in masks.items()
                         if p % d == 0 and q % e == 0)
            assert masked == direct
            assert abs(masked - bool(factors)) <= comb(len(factors), k)

        # Two independent ways to count the square of the binomial error.
        by_input = sum(comb(len(factors), k) ** 2
                       for factors in point_sets.values())
        by_union = 0
        pairs = list(combinations(primes, k))
        for left, right in product(pairs, repeat=2):
            by_union += counts[tuple(sorted(set(left) | set(right)))]
        assert by_input == by_union
        all_square_counts += 1
    assert sum(not factors for factors in point_sets.values()) == (
        n // 2 - sum((-1) ** (len(group) + 1) * count
                     for group, count in counts.items())
    )
    return len(counts), all_square_counts


def bandwise_replay(n, bands):
    def expand(prime_terms):
        masks = Counter()
        for selected, coefficient in prime_terms:
            for allocation in product(range(3), repeat=len(selected)):
                d = prod(prime for prime, pick in zip(selected, allocation)
                         if pick != 1)
                e = prod(prime for prime, pick in zip(selected, allocation)
                         if pick != 0)
                assert (d, e) not in masks
                masks[d, e] = coefficient * (-1) ** allocation.count(2)
        return masks

    upper_bands = [
        [(selected, (-1) ** len(selected))
         for degree in range(3) for selected in combinations(band, degree)]
        for band in bands
    ]
    error_bands = [[(selected, 1) for selected in combinations(band, 3)]
                   for band in bands]

    def multiply(polynomials):
        return [(sum((term[0] for term in factors), ()),
                 prod(term[1] for term in factors))
                for factors in product(*polynomials)]

    upper = expand(multiply(upper_bands))
    error = expand([
        item for k, replacement in enumerate(error_bands)
        for item in multiply(upper_bands[:k] + [replacement] + upper_bands[k+1:])
    ])
    assert upper[1, 1] == 1 and (1, 1) not in error
    actual_upper = actual_error = actual_rough = 0
    for p in range(1, n, 2):
        q = n - p
        hits = [sum(p % prime == 0 or q % prime == 0 for prime in band)
                for band in bands]
        local_upper = [1 - h + comb(h, 2) for h in hits]
        direct_q = prod(local_upper)
        direct_h = sum(comb(h, 3) * prod(local_upper[:k] + local_upper[k+1:])
                       for k, h in enumerate(hits))
        indicator = int(not any(hits))
        assert 0 <= direct_q - indicator <= direct_h <= 2 ** sum(hits)
        assert direct_q == sum(c for (d, e), c in upper.items()
                               if p % d == 0 and q % e == 0)
        assert direct_h == sum(c for (d, e), c in error.items()
                               if p % d == 0 and q % e == 0)
        actual_upper += direct_q
        actual_error += direct_h
        actual_rough += indicator
    assert 0 <= actual_upper - actual_rough <= actual_error

    def modeled(masks):
        return sum(Fraction(c, lcm(d, e)) for (d, e), c in masks.items()
                   if n % (d * e // lcm(d, e)) == 0)

    model_rough = prod(
        1 - Fraction(1 + int(n % prime != 0), prime)
        for band in bands for prime in band
    )
    model_upper, model_error = modeled(upper), modeled(error)
    assert 0 <= model_upper - model_rough <= model_error
    assert abs(actual_upper - n * model_upper / 2) <= len(upper)
    assert abs(actual_error - n * model_error / 2) <= len(error)
    return len(upper) + len(error)


def main():
    u, v = 5, 11
    cases = [(n, modulus) for modulus in (16, 32, 64, 128)
             for n in (12 * modulus, 15 * modulus, 17 * modulus)]
    integers = arithmetic(max(n for n, _ in cases), u, v)
    masks = above = crt = moments = band_masks = 0
    for n, modulus in cases:
        mask_count, above_count = mask_replay(n, modulus, integers, v)
        crt_count, moment_count = sieve_replay(n, (3, 5, 7, 11, 13))
        band_masks += bandwise_replay(n, ((3, 5, 7), (11, 13, 17)))
        masks += mask_count
        above += above_count
        crt += crt_count
        moments += moment_count
    assert above
    print(f"{len(cases)} dyadic targets, {masks} masked high/low splits, "
          f"{above} signed terms above the target size")
    print(f"{crt} CRT counts and {moments} squared Bonferroni replays passed")
    print(f"{band_masks} bandwise upper/error masks passed direct and model checks")


if __name__ == "__main__":
    main()
