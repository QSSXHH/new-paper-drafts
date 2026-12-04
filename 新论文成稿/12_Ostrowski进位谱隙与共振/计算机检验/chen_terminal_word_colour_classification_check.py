"""Exact bottom labels, all-centre character tests and even target witnesses."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd
from pathlib import Path
from random import Random
from runpy import run_path


HERE = Path(__file__).resolve().parent
PREVIOUS = run_path(str(HERE / "check_growing_terminal_colour_groups.py"))
GEOMETRY = run_path(str(HERE / "check_single_middle_cap_colour.py"))
TRIPLES = run_path(str(HERE / "check_consecutive_exception_triple.py"))
continuants = PREVIOUS["continuants"]
original_colour = PREVIOUS["original_colour"]
integer, plus, minus, scale = (GEOMETRY[key] for key in ("integer", "plus", "minus", "scale"))


def bottom_sectors(caps, start, q, modulus):
    last = len(caps) - 1
    label = 0
    for offset in range(last - start + 1):
        label = (label + (-1)**offset * caps[last - offset]) % modulus
        lo = q[last] - q[last - offset]
        hi = q[last] - q[last - offset - 1] if last - offset > start else q[last]
        yield lo, hi, label


def check_bottom_recursion(caps, start, g, generator, counts):
    q, p = continuants(caps)
    last = len(caps) - 1
    h = {start - 1: 1, start: 1}
    for i in range(start, last):
        h[i + 1] = (caps[i] * h[i] + h[i - 1]) % g
    row = 1 - caps[last] - h[last - 1], h[last] - 1
    for index, (lo, hi, expected) in enumerate(bottom_sectors(caps, start, q, g)):
        assert lo < hi
        for value in {lo, hi - 1, generator.randrange(lo, hi)}:
            returned = value + q[last - 1] - (q[last] if index else 0)
            before, before_label, _ = original_colour(value, start, last, caps, q, p, g)
            after, after_label, _ = original_colour(returned, start, last, caps, q, p, g)
            label_difference = sum(weight * (x - y) for weight, x, y in zip(row, after_label, before_label))
            jump = after - before - label_difference - row[0] - (row[1] if index else 0)
            assert jump % g == expected
            counts["exact_full_word_jump_checks"] += 1
    counts["full_word_inputs"] += 1


def combine_intervals(sectors):
    out = []
    for lo, hi, label in sectors:
        if out and out[-1][2] == label:
            out[-1] = out[-1][0], hi, label
        else:
            out.append((lo, hi, label))
    return out


def minimum_mismatch(caps, start, g, counts):
    """Minimize over all reflection points of the entire real line, exactly."""
    q, _ = continuants(caps)
    last = len(caps) - 1
    sectors = combine_intervals(bottom_sectors(caps, start, q, g))
    phases = {
        ell: [(lo, hi, ell * label % g) for lo, hi, label in sectors if ell * label % g]
        for ell in range(g)
    }
    minima = []
    for h, k in product(range(g), repeat=2):
        if h == k == 0:
            continue
        left, right = phases[h], phases[k]
        total = sum(hi - lo for lo, hi, _ in (*left, *right))
        overlap_terms = []
        cuts = {0, 2 * q[last]}
        for (a, b, x), (c, d, y) in product(left, right):
            overlap_terms.append((a, b, c, d, 2 if x == y else 1))
            cuts.update((a + c, a + d, b + c, b + d))
        # Outside these cuts the overlap area is zero; between cuts it is affine.
        minimum = min(total - sum(weight * max(0, min(b, z - c) - max(a, z - d))
                                  for a, b, c, d, weight in overlap_terms) for z in cuts)
        minima.append(minimum)
        counts["exact_character_reflection_minima"] += 1
    counts["all_reflections_cap_words"] += 1
    return Fraction(min(minima), q[last]), q


def prime_fixtures(counts):
    prefix = (2, 1, 2)
    linear_margins = []
    for prime in (2, 3, 5, 7):
        primesafe_b = 3 if prime == 2 else 2
        for a, b, c in product((*range(1, prime), prime + 1), (1, primesafe_b), range(1, prime)):
            pure = prefix + (a, b, c)
            minimum, _ = minimum_mismatch(pure, len(prefix), prime, counts)
            possible_lock = b == 1 and (a % prime == 1 or (a % prime == prime - 1 and c == 1))
            assert (minimum == 0) == possible_lock, (prime, a, b, c, minimum)
            if possible_lock:
                for separation in (0, 1, 4, 16):
                    caps = prefix + (1,) + (prime,) * separation + (a, b, c)
                    minimum, q = minimum_mismatch(caps, len(prefix), prime, counts)
                    ratio = Fraction(q[len(prefix)], q[len(caps) - 1])
                    assert minimum > 0 and minimum >= ratio / (10**7 * (max(caps) + 2)**5)
                    linear_margins.append(minimum / ratio)
    print(f"Min exact one-dimensional predecessor margin: {min(linear_margins)} times q_d/q_b.")


def composite_fixtures(counts):
    prefix = (2, 1, 2, 1, 3, 4, 2, 5)
    for g in (4, 6, 8, 9, 10, 12):
        usable = []
        for a, b, c in product(range(1, g + 2), range(2, g + 2), range(1, g + 2)):
            if gcd(b * c, g) == 1 and gcd(g, a, c - b) == 1 and (c - b) % g:
                usable.append((a, b, c))
        for terminal in usable[:12]:
            minimum, _ = minimum_mismatch(prefix + terminal, 3, g, counts)
            assert minimum > 0, (g, terminal)
            counts["composite_terminal_fixtures"] += 1


def diagonal_defect(law, tile):
    value = integer(0)
    for x, y in tile.translate:
        value = plus(value, scale(law[x, y], (-1)**(x + y)))
    if tile.compare(value, integer(0)) < 0:
        value = scale(value, -1)
    return minus(integer(1), value)


def sharp_even_target(gap, counts):
    caps = [2] * 40
    if continuants(caps)[0][-1] % 2:
        caps.append(2)
    previous = len(caps)
    caps.append(1)
    caps.extend([2] * gap)
    if continuants(caps)[0][-2] % 2 == 0:
        caps.append(2)
    last = len(caps) + 2
    caps.extend((1, 1, 1))
    caps.extend([2] * 80)
    top = len(caps) - 1
    alpha = GEOMETRY["EventuallyPeriodic"](caps, (2,), len(caps) + 2)
    q = alpha.q
    target = 2 * q[top] - 1 - q[previous] - q[last]
    assert target % 2 == 0 and q[top] < target < q[top + 1]
    sheet_sum = sum(GEOMETRY["floor"](scale(alpha.value, n + 1), alpha.rad) % 2
                    for n in (1, target - 1))
    first = GEOMETRY["DefectTiles"](alpha, previous, 2)
    second = GEOMETRY["DefectTiles"](alpha, last, 2)
    singleton = diagonal_defect(first.exact_colour_law(target, sheet_sum), first)
    terminal = diagonal_defect(TRIPLES["deep_overlay"](second, (1, 1, 1), target, sheet_sum), second)
    union_bound = plus(singleton, terminal)
    ratio = Fraction(q[previous], q[last])
    assert second.compare(union_bound, integer(100 * ratio)) < 0
    assert q[last] * q[last] < q[top] * q[previous]
    counts["actual_even_target_linear_upper_witnesses"] += 1
    print(f"Physical even target, inner gap >= {gap}: exact sum of cluster deficits < 100 q_d/q_b.")


def main():
    counts = Counter()
    generator = Random(20261202)
    for g, length in product((2, 3, 4, 5, 7, 9), (3, 4, 9, 33, 129, 513)):
        caps = (2, 1, 2) + tuple(generator.randint(1, g + 1) for _ in range(length))
        check_bottom_recursion(caps, 3, g, generator, counts)
    prime_fixtures(counts)
    composite_fixtures(counts)
    for gap in (8, 14, 30):
        sharp_even_target(gap, counts)
    for label, count in sorted(counts.items()):
        print(f"{label} = {count}")


if __name__ == "__main__":
    main()
