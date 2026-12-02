"""Rational scale and exact integer checks of the high Chen modulus cell."""

from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod


def check_scales():
    width = Q(1, 25000)
    q = Q(".296")
    small = tuple(map(Q, (".039", ".038", ".037", ".036", ".035", ".034")))
    assert all(left - right > 2 * width for left, right in zip(small, small[1:]))
    assert Q(".252") < q - width < q + width < Q(".330")
    assert small[0] + width < Q(".108")
    assert small[-1] - width > Q(".0339")

    prefix = tuple(q + sum(small[:j]) + 3 * small[j] for j in (0, 2, 4))
    assert prefix == tuple(map(Q, (".413", ".484", ".551")))
    assert all(value + cardinality * width < Q(".560")
               for value, cardinality in zip(prefix, (4, 6, 8)))
    modulus = q + sum(small)
    assert modulus == Q(".515")
    assert Q(".499") < modulus - 7 * width < modulus + 7 * width < Q(".560")
    assert 2 * (modulus - 7 * width) - 1 > Q(".0294")
    proper = sum(small[:-1]) + 5 * width
    assert q + width + proper < Q(".482")
    assert proper < Q(".190") and 2 * Q(".220") + 3 * proper < 1

    outer = sum(small[:3]) + 3 * width
    inner = sum(small[3:]) + 3 * width
    assert outer < Q(".116") and 2 * Q(".118") + 3 * outer + 4 * inner < 1

    print("Rosser cell: odd prefix exponents .413, .484, .551; joint exponent .515.")
    print(f"Exact margins: off-diagonal period ratio exponent {2*(modulus-7*width)-1}, "
          f"proper conductor exponent {proper}, full-cofactor splitting slack "
          f"{1-2*Q('.118')-3*outer-4*inner}.")

    checked = 0
    for allocation in product(range(3), repeat=7):
        factors = [sum(beta - width for beta, index in zip((q,) + small, allocation)
                       if index == group) for group in range(3)]
        first, second, third = factors
        short = Q(".20") - width
        assert (first > Q(".20") + width or 2 * short + second + 2 * third > 1 or
                Q(7, 32) + short + first + 5 * second + 2 * third > 2)
        checked += 1
    print(f"{checked} three-bin allocations fail one of the cited growing-residue inequalities.")


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def crt_pair(a, k, b, other):
    common = gcd(k, other)
    if (b - a) % common:
        return None
    quotient = other // common
    lift = ((b - a) // common * pow(k // common, -1, quotient)) % quotient
    return (a + k * lift) % lcm(k, other)


def choose_target(r, k, other_r, other_k, sample, max_product):
    target = crt_pair(r * sample, k, other_r * sample, other_k)
    period = lcm(k, other_k)
    if target is None:
        target, period = r * sample % k, k
    target += (max_product // period + 2) * period
    while target % 2 or gcd(target, k * other_k) != 1:
        target += period
    return target


def fibonacci_places(n):
    places = [1, 2]
    while places[-1] <= n:
        places.append(places[-1] + places[-2])
    return places


def parity(n, places):
    answer = 0
    previous_chosen = False
    for place in reversed(places):
        if place <= n:
            assert not previous_chosen
            n -= place
            answer ^= 1
            previous_chosen = True
        else:
            previous_chosen = False
    assert n == 0
    return answer


def reflection(target, n, places):
    assert 0 <= n <= target
    return 1 - 2 * (parity(n, places) ^ parity(target - n, places))


def indic(n, target, modulus):
    return int((n - target) % modulus == 0)


def local_product(n, target, factors, selected):
    weight = Q(1)
    for prime in factors:
        local = Q(indic(n, target, prime))
        if prime in selected and n % prime:
            local -= Q(1, prime - 1)
        weight *= local
    return weight


def kernel(target, r, other_r, first, second, sample, selected_first, selected_second):
    places = fibonacci_places(target)
    return sum(reflection(target, r * m, places) * reflection(target, other_r * m, places)
               * local_product(r * m, target, first, selected_first)
               * local_product(other_r * m, target, second, selected_second)
               for m in sample)


def check_kernels():
    small_a = (61, 71, 79, 89, 101, 107)
    small_b = (67, 73, 83, 97, 103, 109)
    left = (307,) + small_a
    disjoint = (311,) + small_b
    common = (311, 61) + small_b[1:]
    same_q = (307,) + small_b
    sample = tuple(n for n in range(367, 424) if is_prime(n))
    seed = 401
    assert seed in sample
    assert all(is_prime(p) for p in set(left + disjoint + common + same_q))
    cases = ((127, 137, disjoint, True), (149, 271, common, True),
             (149, 149, left, True), (149, 149, same_q, True),
             (127, 137, same_q, False))
    checks = 0
    for r, other_r, right, active in cases:
        assert is_prime(r) and is_prime(other_r)
        k, other = prod(left), prod(right)
        target = choose_target(r, k, other_r, other, seed, max(r, other_r) * max(sample))
        direct = [m for m in sample if indic(r*m, target, k) and indic(other_r*m, target, other)]
        radius = lcm(k, other)
        assert direct == ([seed] if active else [])
        inverse = crt_pair(target * pow(r, -1, k), k, target * pow(other_r, -1, other), other)
        expected = [] if inverse is None else [m for m in sample if (m - inverse) % radius == 0]
        assert direct == expected
        raw = kernel(target, r, other_r, left, right, sample, (), ())
        assert abs(raw) == len(direct)
        for first, second in product(((), left[:1], left[1:], left),
                                     ((), right[:1], right[1:], right)):
            centred = kernel(target, r, other_r, left, right, sample, first, second)
            assert abs(centred - raw) < Q(1, 4)
            if active:
                assert abs(centred) > Q(1, 2)
            checks += 1
    print(f"{checks} centred kernels with exact Fibonacci signs, including a shared small prime.")
    return left, common, sample


def check_envelope(left, right, sample):
    k, other = prod(left), prod(right)
    common = gcd(k, other)
    assert common == 61
    r_values = (127, 137, 149, 271)
    target = choose_target(149, k, 271, other, 401, max(r_values) * max(sample))
    prime_factors = {k: left, other: right}
    layouts = ({(1, k): 1, (1, other): 1},
               {(common, k): 1, (common, other): 1},
               {(common, k): 2, (1, k): -1, (common, other): 2, (1, other): -1})
    for layout in layouts:
        outer_values = {outer for outer, _ in layout}
        assert all(sum(value for (_, modulus), value in layout.items() if modulus == q) == 1
                   for q in (k, other))
        raw_energy = centred_energy = row_energy = raw_mass = 0
        for outer in outer_values:
            terms = [(r, modulus, abs(value)) for (o, modulus), value in layout.items()
                     if o == outer for r in r_values]
            for m in sample:
                mass = sum(weight for r, modulus, weight in terms if indic(r*m, target, modulus))
                raw_mass += mass
                row_energy += mass * mass
            for (r, modulus, weight), (other_r, other_modulus, other_weight) in product(terms, repeat=2):
                primes, other_primes = prime_factors[modulus], prime_factors[other_modulus]
                raw = kernel(target, r, other_r, primes, other_primes, sample, (), ())
                centred = kernel(target, r, other_r, primes, other_primes, sample, primes, other_primes)
                raw_energy += weight * other_weight * abs(raw)
                centred_energy += weight * other_weight * abs(centred)
        assert raw_energy == row_energy and raw_mass > 0
        assert len(outer_values) * len(sample) * raw_energy >= raw_mass**2
        assert centred_energy >= raw_energy / Q(4)
    print(f"{len(layouts)} exact weighted envelope checks, including a signed nonunique split.")


def subsets(values):
    for size in range(len(values) + 1):
        yield from combinations(values, size)


def check_primitive_inverse(left, right, sample):
    q, *small = left
    target = choose_target(149, prod(left), 271, prod(right), 401, 271*max(sample))
    small_modulus = prod(small)
    checks = 0
    for r, m in product((127, 137, 149, 271), sample):
        n = r * m
        assert gcd(n, small_modulus) == 1
        full = prod(p - 1 for p in small) * indic(n, target, small_modulus)
        proper_sum = full_primitive = 0
        for e in subsets(small):
            local = prod((p - 1) * indic(n, target, p) - 1 for p in e)
            inverse = sum((-1)**(len(e)-len(s)) * prod(p-1 for p in s)
                          * indic(n, target, prod(s)) for s in subsets(e))
            assert local == inverse
            if len(e) < len(small):
                proper_sum += local
            else:
                full_primitive = local
            checks += 1
        assert proper_sum + full_primitive == full
        assert (indic(n, target, q * small_modulus) == indic(n, target, small_modulus)
                * (local_product(n, target, (q,), (q,)) + Q(int(n % q != 0), q - 1)))
    print(f"{checks} exact cofactor conductors checked by primitive inversion.")


def main():
    check_scales()
    left, right, sample = check_kernels()
    check_envelope(left, right, sample)
    check_primitive_inverse(left, right, sample)


if __name__ == "__main__":
    main()
