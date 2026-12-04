"""Exact replays for bounded cap defects and the rounded-residue islands."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path


previous = run_path(str(Path(__file__).with_name(
    "check_chen_v088_true_reflection_width_chain.py"
)))


def distance(value):
    fractional = value % 1
    return min(fractional, 1 - fractional)


def rounded_cap(nominal, modulus, residue):
    lower = nominal - (nominal - residue) % modulus
    upper = lower + modulus
    return lower if nominal - lower <= upper - nominal else upper


def perturbed_caps(base, length, bound, kind):
    values = []
    for index in range(length):
        nominal = base + index
        if kind == "extreme":
            cap = nominal + (-1)**index * bound
        elif kind == "irregular":
            cap = nominal + (index**3 + 3 * index + base) % (2 * bound + 1) - bound
        elif kind == "retained":
            cap = nominal if index % 5 in (0, 4) else nominal - bound
        else:
            cap = rounded_cap(nominal, 2 * bound + 1, 1 % (2 * bound + 1))
        assert abs(nominal - cap) <= bound
        values.append(cap)
    return values


def lags_and_small_arcs():
    counts = Counter()
    for bound, kind, base in product(
            range(5), ("extreme", "irregular", "retained", "rounded"), (510, 2717)):
        length = 96 + 17 * bound
        possible_denominators = 2 * bound + 1
        radii = Fraction(1, 32 * possible_denominators * length)
        caps = perturbed_caps(base, length, bound, kind)
        rationals = {Fraction(n, q) for q in range(1, possible_denominators + 1)
                     for n in range(q)}
        probes = {Fraction(n, q) for q in (37, 67, 113) for n in range(q)}
        probes.update(
            (Fraction(n, q) + multiplier * radii) % 1
            for q in range(1, 4 * bound + 2)
            for n in range(q) if gcd(n, q) == 1
            for multiplier in (-3, -1, Fraction(-1, 2), 0, Fraction(1, 2), 1, 3)
        )
        for theta in probes:
            if any(distance(theta - rational) < radii for rational in rationals):
                continue
            n, q = theta.numerator, theta.denominator
            drivers = 0
            for cap in caps:
                numerator = cap * n % q
                if min(numerator, q - numerator) * (65536 * (bound + 1)) >= q:
                    drivers += 1
            assert 128 * drivers >= length, (bound, kind, theta, drivers)
            counts["exterior"] += 1

        selected = list(range(0, length // 4, 2)) + list(range(3 * length // 4, length, 2))
        anchor = caps[length // 2]
        near_probes = {radii * Fraction(step, 257) for step in range(-257, 258, 11)}
        for integer, offset in product(range(-16, 17), (Fraction(-1, 3), 0, Fraction(1, 3))):
            local_theta = (integer + offset) / anchor
            if abs(local_theta) <= radii:
                near_probes.add(local_theta)
        for theta in near_probes:
            norm = sum(distance(caps[index] * theta)**2 for index in selected)
            target = length * distance(anchor * theta)**2 + length**3 * theta**2
            assert 16384 * norm >= target, (bound, kind, theta)
            counts["central"] += 1
            if kind != "retained":
                continue
            for rational in rationals - {0}:
                q = rational.denominator
                closest = min(range(q), key=lambda residue: distance(residue * rational + anchor * theta))
                other_caps = [cap for cap in caps if cap % q != closest]
                assert len(other_caps) >= length // 5 - 1
                assert all(distance(cap * (rational + theta)) >= Fraction(1, 4 * q)
                           for cap in other_caps)
                counts["nonzero_arc"] += 1
    return counts


def retained_residues():
    checked = 0
    for p in range(2, 12):
        for cardinality in range(1, min(p + 1, 5)):
            for retained in combinations(range(p), cardinality):
                first = retained[0]
                g_zero = gcd(p, *(index + 2 for index in retained))
                g_one = gcd(p, *(index - first for index in retained))
                for q in range(2, 10):
                    residues = {(index + 2) % q for index in range(lcm(p, q))
                                if index % p in retained}
                    assert (residues == {0}) == (g_zero % q == 0)
                    assert (len(residues) == 1) == (g_one % q == 0)
                    if len(residues) == 1:
                        residue = next(iter(residues))
                        for index in range(2 * p, 4 * p):
                            rounded = rounded_cap(index + 2, q, residue)
                            assert abs(rounded - index - 2) <= q // 2
                            assert rounded % q == residue
                            if index % p in retained:
                                assert rounded == index + 2
                    checked += 1
    return checked


def root_sum_orbits():
    checked = 0
    for q in range(2, 13):
        for c, h in product(range(q), range(-8, 9)):
            d = gcd(c, q)
            q_reduced = q // d
            c_inverse = pow(c // d, -1, q_reduced) if q_reduced > 1 else 0
            lifts = [b for b in range(q) if (d * h + b * c) % q == 0]
            assert len(lifts) == d
            assert all((b + c_inverse * h) % q_reduced == 0 for b in lifts)
            for b_e in range(-8, 9):
                phases = Counter(Fraction(-b * b_e, q) % 1 for b in lifts)
                if b_e % d == 0:
                    expected = Fraction(c_inverse * h * b_e, q) % 1
                    assert phases == {expected: d}
                else:
                    order = d // gcd(d, b_e)
                    anchor = next(iter(phases))
                    assert phases == {(anchor + Fraction(i, order)) % 1: d // order
                                      for i in range(order)}
                checked += 1
    return checked


def prefix_value(word, q, level):
    return sum(word[i] * q[i] for i in range(level))


def physical_paths(caps, q, target, leaves, end, modulus=None, residue=0):
    checked = islands = residue_phases = 0
    lock = 2
    digit_word = previous["digits"](q[4] - 1 - target, q[:5])
    signed_prefix = previous["offset_prefix"](digit_word, q)
    anchor = caps[lock]
    for left, right in leaves:
        words = [previous["digits"](label, q[:end + 1]) for label in (left, right)]
        path = []
        for level in range(lock, end + 1):
            labels = tuple(prefix_value(word, q, level) for word in words)
            a, b, _, _ = previous["carry_state"](q, signed_prefix, level, labels)
            path.append((a, b))
        low_sum = sum(sum(word[:lock]) for word in words)
        constant = low_sum - sum(digit_word[lock:end])
        endpoint = sum(path[-1]) - sum(path[0])
        count = sum(b for _, b in path[:-1])
        weighted = sum((caps[lock + i] - anchor) * b for i, (_, b) in enumerate(path[:-1]))
        digit_sum = sum(map(sum, words))
        assert digit_sum == constant + endpoint + anchor * count + weighted
        if end == 4:
            assert path[-1] == (1, 0)
        for small_modulus in (2, 3, 4, 5):
            residue_sum = sum(caps[lock + i] * b for i, (_, b) in enumerate(path[:-1])
                              if caps[lock + i] % small_modulus != 0)
            assert (digit_sum - constant - endpoint - residue_sum) % small_modulus == 0

            # The anchor may itself be outside the provisional common residue.
            for common_residue in range(small_modulus):
                rare_sum = sum((caps[lock + i] - common_residue) * b
                               for i, (_, b) in enumerate(path[:-1])
                               if caps[lock + i] % small_modulus != common_residue)
                rational = Fraction(1, small_modulus)
                offset = (1 - rational * common_residue) / anchor
                phase = (rational + offset) * (digit_sum - constant - endpoint)
                assert (phase - rational * rare_sum - offset * weighted).denominator == 1
                residue_phases += 1
        if modulus is not None:
            assert weighted % modulus == 0
            assert (digit_sum - constant - endpoint) % gcd(modulus, residue) == 0
            for b, ell in product(range(modulus), (-1, 0, 1, 2)):
                offset = (Fraction(ell) - Fraction(b * residue, modulus)) / anchor
                phase = (Fraction(b, modulus) + offset) * (digit_sum - constant - endpoint)
                assert (phase - offset * weighted).denominator == 1
                islands += 1
        checked += 1
    return checked, islands, residue_phases


def true_width_checks():
    counts = Counter()
    for caps, modulus, residue in (
            ([4, 8, 7, 11, 9, 13], None, 0),
            ([3, 7, 7, 9, 11, 11], 2, 1),
            ([4, 6, 6, 10, 10, 14], 4, 2),
            ([4, 6, 8, 8, 10, 12], 2, 0)):
        q, p = previous["continuants"](caps)
        alpha = previous["irrational"](caps, tail=5)
        errors = previous["errors"](alpha, q, p)
        targets = (q[3] + 1, (q[4] + q[3]) // 2)
        for target in targets:
            cells, parents, terminals = previous["check_overlay"](caps, 4, q, alpha, errors, target)
            counts.update(cells=cells, parents=parents, terminals=terminals)
            real_leaves = previous["overlaps"](alpha, q, errors, 3, target)
            checked, islands, phases = physical_paths(caps, q, target, real_leaves, 3, modulus, residue)
            counts.update(haar_paths=checked, physical_islands=islands, rare_phases=phases)
            integer_leaves = ((n, target - n) for n in range(0, target + 1))
            checked, islands, phases = physical_paths(caps, q, target, integer_leaves, 4, modulus, residue)
            counts.update(integer_paths=checked, physical_islands=islands, rare_phases=phases)
    return counts


def main():
    angles = lags_and_small_arcs()
    print(f'{angles["exterior"]} rational exterior tests, {angles["central"]} central bounds, '
          f'{angles["nonzero_arc"]} nonzero rational-arc bounds')
    print(f'{retained_residues()} retained-class gcd tests, {root_sum_orbits()} exact island character sums')
    widths = true_width_checks()
    print(f'{widths["cells"]} exact overlap cells, {widths["parents"]} parent refinements, '
          f'{widths["terminals"]} integer terminal cells')
    print(f'{widths["haar_paths"]} Haar paths and {widths["integer_paths"]} integer paths, '
          f'{widths["physical_islands"]} exact physical island identities')
    print(f'{widths["rare_phases"]} rational-phase tests with variable residue and unchanged anchor')


if __name__ == "__main__":
    main()
