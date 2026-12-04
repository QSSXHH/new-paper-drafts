"""Exact scale and tagged-CRT checks for the fixed-power physical average."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
join = run_path(str(HERE / "chen_polylog_physical_class_check.py"))["join"]


def exponent_certificate():
    eps = Fraction(1, 10**6)
    s0 = Fraction(1, 10**10)
    p_scale = Fraction(1, 10**5)
    kappa = p_scale / 256
    t_min = Fraction(33199, 100000)
    eta_old, eta_new = Fraction(9998, 10000), Fraction(99981, 100000)
    nested_old, nested_new = Fraction(9, 100000), Fraction(8, 100000)
    unit_haar = t_min * (1 - eta_new) / 100000
    nested_haar = nested_new / 100000
    assert eps < t_min * (eta_new - eta_old)
    assert eps < nested_old - nested_new
    assert Fraction(9995, 10000) + eps < eta_old
    assert min(unit_haar, nested_haar) > 6 * s0
    assert min(unit_haar, nested_haar) / 6 > s0
    assert kappa / 5 > 2 * s0
    assert Fraction(1, 10000) - eps > 4 * p_scale
    assert Fraction(499, 1000) + eps < Fraction(1, 2)
    assert Fraction(498, 1000) + eps < Fraction(1, 2)
    minimum_switch_leg = Fraction(332, 1000)
    assert Fraction(998, 1000) + eps / minimum_switch_leg < eta_new * (1 - p_scale)
    assert Fraction(99995, 100000) + eps + kappa < 1
    assert 1 - Fraction(82, 1000) + eps + s0 < 1
    print(f"Arithmetic CRT epsilon = {eps}; unit and nested Haar exponents = {unit_haar}, {nested_haar}.")
    print(f"Static angular exponent = {kappa / 5}; positive margins over 2s0 and all joined cutoffs.")


def ranked_outer_certificate(counts):
    # The same base exponent window is represented by these three candidate primes.
    window = (11, 13, 17)
    h, target = 2, 2
    b = {11: 1, 13: 3, 17: 5}
    ranked = defaultdict(list)
    unranked = defaultdict(list)
    for large_prime in window:
        modulus = h * large_prime
        assert gcd(b[large_prime] * (target - b[large_prime]), modulus) == 1
        for outer in range(1, 516, 2):
            if gcd(modulus, outer) != 1:
                continue
            joined_outer = modulus * outer
            factors = [prime for prime in window if joined_outer % prime == 0]
            rank = factors.index(large_prime)
            for inner in (1, 3, 5, 9, 15, 25):
                if gcd(inner, joined_outer) > 1:
                    continue
                residue, step = join(target, outer * inner, b[large_prime], modulus)
                assert step == joined_outer * inner
                assert gcd(residue, step) == 1
                term = (large_prime, outer, inner, residue, step)
                ranked[joined_outer, rank].append(term)
                unranked[joined_outer].append(term)

    for entries in ranked.values():
        assert len({(p, o) for p, o, _, _, _ in entries}) == 1
        for left, right in product(entries, repeat=2):
            overlap = gcd(left[4], right[4])
            assert (left[3] - right[3]) % overlap == 0
            assert overlap == h * left[0] * left[1] * gcd(left[2], right[2])
            assert lcm(left[4], right[4]) == h * left[0] * left[1] * lcm(left[2], right[2])
            counts["ranked_compatible_inner_pairs"] += 1
    for entries in unranked.values():
        if len({entry[0] for entry in entries}) < 2:
            continue
        conflicts = sum((left[3] - right[3]) % gcd(left[4], right[4]) != 0
                        for left, right in product(entries, repeat=2))
        counts["unranked_incompatible_pairs"] += conflicts
    assert counts["unranked_incompatible_pairs"] > 0
    print("Without a prime-factor rank, the same outer period can have incompatible inner targets.")


def boundary_density_check(counts):
    target = 2_000_000
    for prime, product_of_two, start, length in product(
        (11, 13, 17), (4, 15, 21, 33, 91, 187), (103, 264, 543), (1, 5, 25, 63, 100),
    ):
        modulus = 2 * prime
        physical = next(b for b in range(modulus) if gcd(b * (target - b), modulus) == 1)
        residue = (target - physical) % modulus
        hits = [factor for factor in range(start, start + length)
                if (product_of_two * factor) % modulus == residue]
        if gcd(product_of_two, modulus) > 1:
            assert not hits
        else:
            factor_class = residue * pow(product_of_two, -1, modulus) % modulus
            expected = ((start + length - 1 - factor_class) // modulus
                        - (start - 1 - factor_class) // modulus)
            assert len(hits) == expected and abs(modulus * expected - length) < modulus
        counts["true_third_factor_boundary_intervals"] += 1


def main():
    counts = Counter()
    exponent_certificate()
    ranked_outer_certificate(counts)
    boundary_density_check(counts)
    for label, count in sorted(counts.items()):
        print(f"{label} = {count}")


if __name__ == "__main__":
    main()
