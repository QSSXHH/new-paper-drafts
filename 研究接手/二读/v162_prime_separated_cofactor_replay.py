from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, lcm, prod
from pathlib import Path
from runpy import run_path


def budget_replay():
    f = Fraction
    y = f(275, 1000)
    omega = f(3, 1000)
    pointwise = ((f(905, 1000), f(107, 1000)), (f(893, 1000), f(95, 1000)))
    for cofactor, opposite in pointwise:
        assert f(7, 3) * (opposite + omega) + 2 * y < cofactor
        assert f(30, 13) * (opposite + omega + y) < cofactor
    interval_certificates = (
        (f(870, 1000), f(142, 1000), f(147, 1000)),
        (f(853, 1000), f(125, 1000), f(130, 1000)),
    )
    margin = f(6, 1000)
    discriminants = []
    for cofactor, lower, upper in interval_certificates:
        assert f(30, 13) * y < cofactor
        assert f(30, 13) * (lower + y) > cofactor + f(5, 1000)
        for modulus in (lower, upper):
            assert -modulus <= -margin
            assert (2 * modulus + y) * f(3, 5) - cofactor / 4 - modulus <= -margin
        quadratic = cofactor
        constant = upper - margin
        linear = cofactor + constant - 3 * (2 * upper + y)
        discriminant = linear ** 2 - 4 * quadratic * constant
        assert discriminant < 0
        discriminants.append(discriminant)
    return discriminants


def progression_positions(n, a, b):
    assert gcd(a, b) == 1
    u0 = n * pow(a, -1, b) % b
    v0 = (n - a * u0) // b
    kmin = (1 - u0 + b - 1) // b
    kmax = (v0 - 1) // a
    return [(k, u0 + b * k, v0 - a * k)
            for k in range(kmin, kmax + 1) if (u0 + b * k) % 2], (u0, v0)


def check_cofactor_algebra(divisors, is_prime, mobius, helper):
    v_weights = helper["vaughan"](divisors, is_prime, mobius, 2, 3, False)
    _, remainder, scalar, weight = v_weights
    outside_cases = ((19, 23), (23, 31), (29, 37), (11 * 13, 19), (17, 11 * 13))
    physical_targets = range(2048, 4097, 64)
    region_checks = 0
    mask_checks = 0
    root_checks = 0
    split_checks = 0
    for n, (a, b) in product(physical_targets, outside_cases):
        D = 64
        points, (u0, v0) = progression_positions(n, a, b)
        direct = [(x // a, (n - x) // b) for x in range(1, n, 2) if x % a == (n - x) % b == 0]
        assert [(u, v) for _, u, v in points] == direct
        for k, u, v in points:
            x, y = a * u, b * v
            assert x + y == n and y % 2
            j, j2 = x // D, y // D
            assert j + j2 == n // D - 1
            assert j == Fraction(u, D) * a // 1
            sign = (-1) ** (j.bit_count() + j2.bit_count())
            assert (-1) ** (x.bit_count() + y.bit_count()) == -sign
            assert u == u0 + b * k and v == v0 - a * k
            region_checks += 1
            for d, e in product((1, 3, 5, 7, 9, 15), repeat=2):
                assert gcd(a * b, d * e) == 1
                assert lcm(a * d, b * e) == a * b * lcm(d, e)
                assert (u % d == v % e == 0) == (x % (a * d) == y % (b * e) == 0)
                assert (v % e == 0) == (u % (b * e) == n * pow(a, -1, b * e) % (b * e))
                mask_checks += 1
        for ell in (3, 5, 7):
            roots = [k for k in range(ell) if (u0 + b * k) * (v0 - a * k) % ell == 0]
            assert len(roots) == 1 + bool(n % ell)
            root_checks += 1
        whole = residual = correction = 0
        for _, u, v in points:
            if min(u, v) <= 3:
                continue
            sign = (-1) ** ((a * u // D).bit_count() + (b * v // D).bit_count())
            whole += sign * weight[u] * weight[v]
            residual += sign * remainder[u] * remainder[v]
            correction += sign * (weight[u] * scalar[v]
                                   + scalar[u] * weight[v] - scalar[u] * scalar[v])
        assert whole == residual + correction
        split_checks += 1
    return region_checks, mask_checks, root_checks, split_checks


def relative_sieve_replay():
    groups = ((3, 5, 7), (11, 13, 17))
    outside = ((19, 23), (23, 31))
    upper_factors = [{s: (-1) ** j for j in range(3) for s in combinations(group, j)}
                     for group in groups]
    upper = {tuple(sorted(s + t)): c * d for s, c in upper_factors[0].items()
             for t, d in upper_factors[1].items()}
    envelope = {tuple(sorted(groups[0] + t)): d for t, d in upper_factors[1].items()}
    for s, c in upper_factors[0].items():
        selected = tuple(sorted(s + groups[1]))
        assert selected not in envelope
        envelope[selected] = c

    def run_masks(terms):
        masks = {}
        for subset, value in terms.items():
            for sides in product((1, 2, 3), repeat=len(subset)):
                d = prod(p for p, side in zip(subset, sides) if side & 1)
                e = prod(p for p, side in zip(subset, sides) if side & 2)
                assert (d, e) not in masks
                assert d * e <= prod(subset) ** 2
                masks[d, e] = value * (-1) ** sides.count(3)
        return masks

    upper_masks = run_masks(upper)
    envelope_masks = run_masks(envelope)
    total = 0
    for n, (a, b) in product(range(2048, 4097, 64), outside):
        points, _ = progression_positions(n, a, b)
        for _, u, v in points:
            counts = [sum(u % p == 0 or v % p == 0 for p in group) for group in groups]
            individual = [sum((-1) ** j * comb(count, j) for j in range(3)) for count in counts]
            profile_upper = prod(individual)
            profile_envelope = comb(counts[0], 3) * individual[1] + comb(counts[1], 3) * individual[0]
            assert 0 <= profile_upper - int(not any(counts)) <= profile_envelope
            assert profile_upper == sum(c for (d, e), c in upper_masks.items() if u % d == v % e == 0)
            assert profile_envelope == sum(c for (d, e), c in envelope_masks.items() if u % d == v % e == 0)
            total += 1
    return len(upper_masks) + len(envelope_masks), total


def true_semiprime_example(divisors, is_prime, labels):
    a, b, D = 7, 29, 128
    for u in range(101, 300, 2):
        if not is_prime[u]:
            continue
        for v in range(31, 90, 2):
            if not is_prime[v]:
                continue
            x, y = a * u, b * v
            n = x + y
            if n % D or not min(x, y) >= max(x, y) / 2:
                continue
            assert gcd(x, y) == 1
            assert [r for r in divisors[x] if labels[r]] == [x]
            assert [s for s in divisors[y] if labels[s]] == [y]
            assert labels[x] == -a - u and labels[y] == -b - v
            assert lcm(x, y) == x * y
            return n, x, y, a, b, u, v, lcm(x, y)
    raise AssertionError("expected a true double semiprime in the two size ranges")


if __name__ == "__main__":
    helper = run_path(str(Path(__file__).with_name("v159_prime_high_anchor_replay.py")))
    divisors, is_prime, mobius = helper["arithmetic"](5000)
    print(f"exact averaged margins, quadratic discriminants: {budget_replay()}")
    positions, masks, roots, splits = check_cofactor_algebra(divisors, is_prime, mobius, helper)
    print(f"physical cofactor positions: {positions}, short mask checks: {masks}")
    print(f"local roots: {roots}, reflected Vaughan decompositions: {splits}")
    terms, instances = relative_sieve_replay()
    print(f"unique sieve mask terms: {terms}, actual sifted progression comparisons: {instances}")
    labels, _, _, _ = helper["vaughan"](divisors, is_prime, mobius, 2, 3, True)
    print(f"true high semiprime witness (N,x,y,a,b,u,v,lcm): {true_semiprime_example(divisors, is_prime, labels)}")
