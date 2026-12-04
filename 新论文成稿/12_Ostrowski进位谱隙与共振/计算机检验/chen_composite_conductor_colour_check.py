"""Exact replay of effective orders, labelled resonance and physical centres."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd
from pathlib import Path
from random import Random
from runpy import run_path


HERE = Path(__file__).resolve().parent
JUMPS = run_path(str(HERE / "chen_terminal_word_colour_classification_check.py"))
GEOMETRY = run_path(str(HERE / "check_single_middle_cap_colour.py"))
TRIPLES = run_path(str(HERE / "check_consecutive_exception_triple.py"))
continuants = JUMPS["continuants"]
bottom_sectors = JUMPS["bottom_sectors"]
original_colour = JUMPS["original_colour"]
integer, plus, scale = (GEOMETRY[key] for key in ("integer", "plus", "scale"))


def effective_order(g, divisor, ell):
    reduced = g // divisor
    return reduced // gcd(reduced, ell)


def sheet_row(caps, start, last, divisor):
    older, current = 1, 1
    for i in range(start, last):
        older, current = current, caps[i] * current + older
    terms = 1 - caps[last] - older, current - 1
    assert all(term % divisor == 0 for term in terms)
    return tuple(term // divisor for term in terms)


def closed_formula(caps, visible, divisor, modulus, left, right):
    last = visible[-1]
    if len(visible) == 1:
        return left == right
    if len(visible) == 2:
        first = visible[0]
        final = (caps[last] + (-1)**(last - first) * caps[first]) // divisor
        return left == right and final % modulus == 0
    if len(visible) != 3 or visible != list(range(last - 2, last + 1)) or caps[last - 1] != 1:
        return False
    assert divisor == 1
    a, c = caps[last - 2], caps[last]
    return ((a * a - 1) % modulus == 0 and (a - 1) * (c - 1) % modulus == 0
            and (right - a * left) % modulus == 0)


def reflection_minimum(left, right, denominator):
    total = sum(hi - lo for lo, hi, _ in (*left, *right))
    cuts = {0, 2 * denominator}
    terms = []
    for (a, b, u), (c, d, v) in product(left, right):
        terms.append((a, b, c, d, 2 if u == v else 1))
        cuts.update((a + c, a + d, b + c, b + d))
    scored = []
    for centre in cuts:
        overlap = sum(mult * max(0, min(b, centre - c) - max(a, centre - d))
                      for a, b, c, d, mult in terms)
        scored.append((total - overlap, centre))
    return min(scored)


def check_word(word, g, counts):
    prefix = (2, 1, 2)
    start = len(prefix)
    caps = prefix + tuple(word)
    q, _ = continuants(caps)
    divisor = gcd(g, *word)
    orders = [effective_order(g, divisor, ell) for ell in range(g)]
    for left, right in product(range(g), repeat=2):
        m1, m2 = orders[left], orders[right]
        if m1 == m2:
            continue
        if m2 % m1 == 0:
            left, right, m1, m2 = right, left, m2, m1
        assert all(m2 * right * cap % g == 0 for cap in word)
        assert any(m2 * left * cap % g != 0 for cap in word)
        counts["asymmetric_power_checks"] += 1

    for modulus in sorted(set(orders) - {1}):
        visible = [j for j in range(start, len(caps)) if caps[j] // divisor % modulus]
        assert gcd(modulus, *(caps[j] // divisor for j in visible)) == 1
        first, last = visible[0], visible[-1]
        denominator = q[last]
        row = sheet_row(caps, first, last, divisor)
        sectors = list(bottom_sectors(caps[:last + 1], first, q, modulus * divisor))
        primitive = [ell for ell in range(modulus) if gcd(ell, modulus) == 1]
        supports = {}
        for ell in primitive:
            intervals = [(lo, hi, ell * (label // divisor) % modulus)
                         for lo, hi, label in sectors]
            supports[ell] = [part for part in JUMPS["combine_intervals"](intervals) if part[2]]
        for left, right in product(primitive, repeat=2):
            minimum, centre = reflection_minimum(supports[left], supports[right], denominator)
            resonant = closed_formula(caps, visible, divisor, modulus, left, right)
            assert (minimum == 0) == resonant, (g, word, modulus, left, right, minimum)
            if resonant:
                expected_centre = denominator - q[first] if len(visible) == 2 else denominator
                assert centre == expected_centre
                assert all((left - right) * term % modulus == 0 for term in row)
                counts["closed_resonances"] += 1
            else:
                assert minimum * (4 * (max(caps) + 2)) >= q[first]
            if divisor > 1 or last < len(caps) - 1:
                counts["reduced_or_trimmed_reflections"] += 1
            counts["exact_all_real_centre_checks"] += 1
    counts["ambient_cap_words"] += 1


def two_site_tile_reflection(modulus, gap, counts):
    """Check the three actual return branches at the two-site centre."""
    first = 3
    last = first + gap
    terminal = 1 if gap % 2 else modulus - 1
    caps = (2, 1, 2, 1) + (modulus,) * (gap - 1) + (terminal,)
    q, p = continuants(caps)
    row = sheet_row(caps, first, last, 1)
    cutoff = q[last - 1] - q[first]
    branches = (
        (0, cutoff, cutoff - 1, (1, 1)),
        (cutoff, q[last], q[last] + cutoff - 1, (1, 0)),
        (cutoff, q[last - 1], q[last - 1] + cutoff - 1, (2, 1)),
    )

    @lru_cache(maxsize=None)
    def phase(value):
        colour, sheet, _ = original_colour(value, first, last, caps, q, p, modulus)
        return (colour - sum(x * y for x, y in zip(sheet, row))) % modulus

    phase_set = set()
    for lo, hi, reflecting_sum, shift in branches:
        for value in range(lo, hi):
            reflected = reflecting_sum - value
            assert lo <= reflected < hi
            root = phase(value) + phase(reflected) - sum(x * y for x, y in zip(shift, row))
            phase_set.add(root % modulus)
            counts["exact_sparse_pair_tile_branches"] += 1
    assert len(phase_set) == 1


def composite_involution_overlay(g, caps, left, right, counts):
    prefix = (2, 1, 2)
    last = len(prefix) + 2
    alpha = GEOMETRY["EventuallyPeriodic"](prefix + caps, (2,))
    tile = GEOMETRY["DefectTiles"](alpha, last, g)
    law = TRIPLES["deep_overlay"](tile, caps, -tile.q - 1, 0)
    supported = [(x, y) for (x, y), area in law.items() if area != integer(0)]
    assert len({(left * x + right * y) % g for x, y in supported}) == 1
    assert len({(x + y) % g for x, y in supported}) > 1
    counts["exact_composite_mixed_lock_area_entries"] += len(law)
    print(f"Exact full area check at the mixed centre: g={g}, caps={caps}, character=({left},{right}).")


def near_physical_centre(gap, counts):
    caps = [6] * 40
    if continuants(caps)[0][-1] % 2:
        caps.append(6)
    first = len(caps)
    caps.append(1)
    caps.extend([2] * (gap + gap % 2))
    last = len(caps)
    caps.append(1)
    caps.extend([6] * 80)
    top = len(caps) - 1
    alpha = GEOMETRY["EventuallyPeriodic"](caps, (6,), len(caps) + 2)
    q = alpha.q
    target = 2 * q[top] - 1 - q[first] - q[last]
    assert target % 2 == 0 and q[top] < target < q[top + 1]
    tile = GEOMETRY["DefectTiles"](alpha, last, 6)
    total = integer(0)
    for position in (first, last):
        for denomin in q[position - 1:position + 1]:
            distance = TRIPLES["torus_norm"](tile, scale(alpha.value, 2 * q[top] * denomin))
            total = plus(total, distance)
    assert tile.compare(total, integer(Fraction(10 * q[last], q[top]))) < 0
    assert q[last]**2 < q[first] * q[top]
    counts["even_target_composite_physical_witnesses"] += 1
    print(f"Modulo six physical even target: {last-first-1} invisible true exceptions, exact displacement < 10 q_t/q_J.")


def check_mod_six_subgroups():
    restrictions = Counter()
    for character in product(range(6), repeat=2):
        if character == (0, 0):
            continue
        active = tuple(modulus for modulus in (3, 2)
                       if any(coordinate % modulus for coordinate in character))
        restrictions[active] += 1
    assert restrictions == {(3,): 8, (2,): 3, (3, 2): 24}
    colors = Counter(tuple((x + y) % 6 for x, y in zip(even, triple))
                     for even in product(range(0, 6, 2), repeat=2)
                     for triple in product(range(0, 6, 3), repeat=2))
    assert len(colors) == 36 and set(colors.values()) == {1}

    for cap, expected in ((2, Fraction(8, 23)), (3, Fraction(16, 89))):
        caps = (2, 1, 2) + (cap,) * 3
        q, _ = continuants(caps)
        sectors = list(bottom_sectors(caps, 3, q, 6))
        modulus = 6 // cap
        units = [unit for unit in range(modulus) if gcd(unit, modulus) == 1]
        supports = [[(lo, hi, unit * (label // cap) % modulus)
                     for lo, hi, label in sectors if label % 6]
                    for unit in units]
        deficit = min(reflection_minimum(s, t, q[len(caps)-1])[0]
                      for s, t in product(supports, repeat=2))
        assert Fraction(deficit, q[len(caps)-1]) == expected
    print("Modulo six subgroups: 35 character restrictions, 36 unique color sums, exact deficits 8/23 and 16/89.")


def main():
    counts = Counter()
    generator = Random(20261202)
    for g in (4, 6, 8, 9, 10, 12, 16):
        for length, _ in product((1, 2, 3, 4, 8, 17), range(4)):
            divisors = [d for d in range(1, g) if g % d == 0]
            scale_by = generator.choice(divisors)
            word = [scale_by * generator.randint(1, g // scale_by + 2) for _ in range(length)]
            check_word(word, g, counts)
        for gap in (1, 2, 4, 8, 17):
            check_word((1,) + (g,) * (gap - 1) + (1 if gap % 2 else g - 1,), g, counts)
        check_word((1, 1, 1, 1), g, counts)
    for g, word in ((6, (2, 3) * 3), (10, (2, 5) * 3), (12, (2, 3) * 3),
                    (8, (3, 1, 5)), (12, (5, 1, 4)), (16, (8,) * 6 + (3, 1, 5)),
                    (12, (2, 12, 10)), (6, (2,) * 17 + (1,) + (2,) * 12)):
        check_word(word, g, counts)
    for modulus, gap in product((2, 3, 4, 6), range(1, 6)):
        two_site_tile_reflection(modulus, gap, counts)
    composite_involution_overlay(8, (3, 1, 5), 1, 3, counts)
    composite_involution_overlay(12, (5, 1, 4), 1, 5, counts)
    for gap in (6, 14, 30):
        near_physical_centre(gap, counts)
    check_mod_six_subgroups()
    for label, count in sorted(counts.items()):
        print(f"{label} = {count}")


if __name__ == "__main__":
    main()
