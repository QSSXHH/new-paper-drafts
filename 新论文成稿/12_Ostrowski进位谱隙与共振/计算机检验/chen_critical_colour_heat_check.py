"""Replay the critical heat profile from actual finite Haar group laws."""

from cmath import exp
from collections import defaultdict
from functools import cmp_to_key
from itertools import product
from math import pi, sqrt
from pathlib import Path
from runpy import run_path


ALGO = run_path(str(Path(__file__).with_name("check_consecutive_exception_triple.py")))
DefectTiles, EventuallyPeriodic = (ALGO[name] for name in ("DefectTiles", "EventuallyPeriodic"))
integer, plus, minus, scale, multiply = (
    ALGO[name] for name in ("integer", "plus", "minus", "scale", "multiply")
)


def exact_sum_law(tiles, target):
    """Keep integer labels in the original-cap overlay of one ordinary tile."""
    first = tiles[0]
    key = cmp_to_key(first.compare)
    pieces = [(rectangle, 0) for rectangle in first.rectangles]
    enclosure = tuple(
        (min((rect[i][0] for rect, _ in pieces), key=key),
         max((rect[i][1] for rect, _ in pieces), key=key))
        for i in (0, 1)
    )
    for i, tile in enumerate(tiles):
        origin = tile.point(target, 0)
        for reflected in ((True,) if i == 0 else (False, True)):
            updated = []
            for sheet in product(*ALGO["lattice_ranges"](tile, enclosure, origin, reflected)):
                coords = (tuple(minus(o, integer(t)) for o, t in zip(origin, sheet))
                          if reflected else tuple(map(integer, sheet)))
                shift = tile.inverse_coordinates(*coords)
                label = tile.alpha.caps[tile.a] * (-1)**(tile.a - 1) * sheet[0]
                for rectangle in tile.rectangles:
                    placed = ALGO["translate"](rectangle, shift, reflected)
                    for other, current in pieces:
                        common = ALGO["clip"](placed, other, key)
                        if common is not None:
                            updated.append((common, current + label))
            pieces = updated
    law = defaultdict(lambda: integer(0))
    for ((x0, x1), (y0, y1)), label in pieces:
        area = multiply(minus(x1, x0), minus(y1, y0), first.alpha.rad)
        law[label] = plus(law[label], area)
    ALGO["check_probability"](law, first)
    return law


def check_finite_group(alpha, start, word, target, moduli=()):
    ordinary = [DefectTiles(alpha, start + j, 1) for j in range(len(word))]
    raw = exact_sum_law(ordinary, target)
    for g in moduli:
        enlarged = [DefectTiles(alpha, start + j, g) for j in range(len(word))]
        phase_offset = 0
        for t1, tg in zip(ordinary, enlarged):
            shift, radical_part = minus(tg.point(target, 0)[0], t1.point(target, 0)[0])
            assert radical_part == 0 and int(shift) == shift
            phase_offset += int(shift) * alpha.caps[t1.a] * (-1)**(t1.a - 1)
        expected = defaultdict(lambda: integer(0))
        for value, mass in raw.items():
            residue = (value + phase_offset) % g
            expected[residue] = plus(expected[residue], mass)
        exact = ALGO["original_overlay"](enlarged, target, 0)
        actual = defaultdict(lambda: integer(0))
        for (a, b), mass in exact.items():
            actual[(a + b) % g] = plus(actual[(a + b) % g], mass)
        assert all(expected[s] == actual[s] for s in range(g))
        if word == (1, 1, 1, 1):
            assert all(scale(exact.get((a, b), integer(0)), g) == expected[(a + b) % g]
                       for a, b in product(range(g), repeat=2))

    probability = [(value, float(a) + float(b) * sqrt(alpha.rad))
                   for value, (a, b) in raw.items()]
    mass = sum(weight for _, weight in probability)
    return [(value, weight / mass) for value, weight in probability]


def profile_error(modulus, distributions):
    repetitions = modulus**2 // (16 * len(distributions))
    mean = variance = 0
    for law in distributions:
        center = sum(i * p for i, p in law)
        mean += repetitions * center
        variance += repetitions * sum((i - center)**2 * p for i, p in law)

    def characteristic(k):
        value = 1
        for law in distributions:
            value *= sum(p * exp(2j*pi*k*i/modulus) for i, p in law)**repetitions
        return value

    coefficients = [characteristic(k) for k in range(modulus)]
    t = variance / modulus**2

    def compare(at):
        actual = sum(phi * exp(-2j*pi*k*at/modulus)
                     for k, phi in enumerate(coefficients))
        z = (at - mean) / modulus
        target = sum(exp(-2*pi*pi*t*k*k + 2j*pi*k*z) for k in range(-25, 26))
        return abs(actual - target)

    return max(compare(at) for at in range(modulus))


def main():
    words = ((1, 1, 1, 1), (2, 1, 1, 1, 1))
    prefix = (2, 1, 2)
    distributions = [
        check_finite_group(EventuallyPeriodic(prefix + word + (2,), (2,)),
                           len(prefix), word, target, moduli=(2, 3) if i == 0 else ())
        for i, (word, target) in enumerate(zip(words, (26, 60)))
    ]
    print("Two exact four-one group overlays verify the unwrapped sum law and uniform conditional anti-diagonals.")
    for modulus in (31, 61, 101):
        error = profile_error(modulus, distributions)
        assert modulus * error < 2, (modulus, error)
        print(f"g={modulus}: pointwise scaled heat-profile error {error:.8g}.")


if __name__ == "__main__":
    main()
