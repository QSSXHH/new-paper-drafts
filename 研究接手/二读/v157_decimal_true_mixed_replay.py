from collections import Counter
from fractions import Fraction
from math import gcd, isqrt, lcm, prod


def is_prime(n):
    return n >= 2 and all(n % p for p in range(2, isqrt(n) + 1))


def prime_power_labels(bound):
    labels = {}
    for p in range(2, bound):
        if not is_prime(p):
            continue
        n = p
        while n < bound:
            labels[n] = p
            n *= p
    return labels


def high_allowed(n, width, forbidden):
    return 10 ** (width - 1) <= n < 10**width and forbidden not in str(n)


def low_allowed(n, width, forbidden):
    return gcd(n, 10) == 1 and forbidden not in str(n).zfill(width)


def replay_carries():
    cases = 0
    for k, h, h0 in [(3, 2, 1), (4, 3, 2)]:
        x, d, h_modulus = 10**k, 10**h, 10**h0
        prime_label = prime_power_labels(x)
        for forbidden in map(str, range(10)):
            allowed = {
                m for m in range(x // 10, x)
                if gcd(m, 10) == 1 and forbidden not in str(m)
            }
            for n in range(x // 2, x, 2 * x // 100):
                n_high, n_low = divmod(n, d)
                cells = []
                for carry in (0, 1):
                    high = [
                        j for j in range(x // d)
                        if high_allowed(j, k - h, forbidden)
                        and high_allowed(n_high - j - carry, k - h, forbidden)
                    ]
                    low = {
                        u for u in range(d)
                        if int(u > n_low) == carry
                        and low_allowed(u, h, forbidden)
                        and low_allowed((n_low - u) % d, h, forbidden)
                    }
                    bucket = Counter(u % h_modulus for u in low)
                    assert sum(v**2 for v in bucket.values()) <= 9 ** (h - h0) * len(low)
                    projection = [h_modulus * bucket[u % h_modulus] for u in range(d)]
                    centered = [d * int(u in low) - projection[u] for u in range(d)]
                    for residue in range(h_modulus):
                        assert sum(centered[residue::h_modulus]) == 0
                    cells.append((high, low, projection, centered))
                direct = {y for y in allowed if n - y in allowed}
                from_cells = {d * j + u for high, low, _, _ in cells for j in high for u in low}
                assert from_cells == direct
                for modulus in (1, 3, 7, 9, 11, 21):
                    true = Counter(
                        prime_label[y] for y in direct
                        if (n - y) % modulus == 0 and y in prime_label
                    )
                    coarse, centered = Counter(), Counter()
                    for high, _, projection, remainder in cells:
                        for j in high:
                            for u in range(d):
                                y = d * j + u
                                if (n - y) % modulus == 0 and y in prime_label:
                                    coarse[prime_label[y]] += projection[u]
                                    centered[prime_label[y]] += remainder[u]
                    for p in true.keys() | coarse.keys() | centered.keys():
                        assert d * true[p] == coarse[p] + centered[p]
                    cases += 1
    return cases


def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def mobius(n):
    primes = [p for p in divisors(n) if is_prime(p)]
    if any(n % p**2 == 0 for p in primes):
        return 0
    return (-1) ** len(primes)


def ramanujan(r, n):
    return sum(d * mobius(r // d) for d in divisors(gcd(r, n)))


def totient(n):
    return sum(gcd(a, n) == 1 for a in range(n))


def replay_ramanujan():
    cases = 0
    moduli = [d for d in range(1, 28) if gcd(d, 10) == 1]
    for d in moduli:
        for n in range(21):
            expected = Fraction(1, totient(d)) if gcd(d, n) == 1 else 0
            assert expected == sum(
                Fraction(mobius(r) * ramanujan(r, n), d * totient(r))
                for r in divisors(d)
            )
            for r in moduli:
                period = lcm(d, r)
                average = Fraction(sum(ramanujan(r, n - a) for a in range(0, period, d)), period)
                assert average == (Fraction(ramanujan(r, n), d) if d % r == 0 else 0)
                cases += 1
    return cases


def replay_sieve():
    cases = 0
    for p_set in [(3,), (7, 11), (3, 7, 11), (3, 7, 13)]:
        modulus = prod(p_set)
        for n in range(60):
            roots = {a for a in range(modulus) if a * (n - a) % modulus == 0}
            right_primes = [p for p in p_set if n % p]
            union = set()
            for e in divisors(prod(right_primes)):
                d = modulus // e
                cell = {a for a in range(modulus) if a % d == 0 and (n - a) % e == 0}
                assert len(cell) == 1 and not (union & cell)
                union.update(cell)
            assert roots == union
            assert len(roots) == prod(1 + int(n % p != 0) for p in p_set)
            cases += 1
    return cases


def replay_exponents():
    # Use exact integer bounds alpha < .955 and gamma > .908.
    assert 9**200 < 10**191
    assert 8**900 * 9**100 > 10**908
    alpha_upper = Fraction(955, 1000)
    gamma_lower = Fraction(908, 1000)
    epsilon = Fraction(1, 2000)
    slopes = []
    for nu, delta in [(Fraction(67, 100), Fraction(1, 4)), (Fraction(91, 100), 0)]:
        upper = (nu - 1) * (1 - alpha_upper / 2) + (1 + delta - gamma_lower + epsilon) / 2
        assert upper < 0
        slopes.append(upper)
    return slopes


if __name__ == "__main__":
    print("Exact genuine Lambda-label carry/projection identities:", replay_carries())
    print("Exact Ramanujan zero-frequency identities:", replay_ramanujan())
    print("Exact disjoint two-prime sieve CRT identities:", replay_sieve())
    print("Rational upper bounds for the GRH exponents:", *replay_exponents())
