"""Rational switching-budget check for the three-factor corollary."""

from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from math import factorial
from pathlib import Path


def integer_convolution():
    path = Path(__file__).with_name("check_four_factor_switching_half.py")
    spec = spec_from_file_location("four_factor_exact_grid", path)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.convolve_cut


def upper_tail_mass(convolve_cut):
    grid = 2500
    cutoff = 300
    limit = grid - cutoff
    scale = 10**8
    reciprocal_weights = [0] * cutoff + [
        (scale + i - 1) // i for i in range(cutoff, limit + 1)
    ]
    histogram = [1]
    upper = Fraction(0)
    for dimension in range(1, 8):
        histogram = convolve_cut(histogram, reciprocal_weights, limit)
        if dimension >= 3:
            upper += Fraction(sum(histogram), factorial(dimension) * scale**dimension)
    return upper


def main():
    a = Fraction(3, 25)
    original_level = Fraction(33, 100)
    switched_level = Fraction(8, 25)
    prime_level = Fraction(661, 2000)
    exponent = Fraction(669, 2000)
    eta = Fraction(99, 100)
    assert original_level < prime_level < eta * exponent
    assert 2 * exponent + prime_level < Fraction(".9998")**2 < 1
    assert switched_level < min(eta / 3, Fraction(1, 2))
    assert switched_level / 3 < a and 3 * a > Fraction(1, 3)
    assert 8 * a < 1 < 9 * a and 2 < original_level / a < 4

    x = Fraction(3, 11)
    assert (1 + x) / (1 - x) == original_level / a - 1
    lower = 4 * sum(x**(2 * j + 1) / (2 * j + 1) for j in range(8)) / original_level
    tail = upper_tail_mass(integer_convolution())
    deduction = 2 / switched_level * tail
    retained = lower - deduction
    assert tail < Fraction(".385077102")
    assert retained > Fraction(".9848")
    report = 10**12
    print(f"Scale {report}, outward rational rounding.")
    print(f"Four-or-more-factor tail upper: {-(-tail * report // 1)}")
    print(f"Original lower coefficient: {lower * report // 1}")
    print(f"Switched deduction upper: {-(-deduction * report // 1)}")
    print(f"Retained coefficient lower: {retained * report // 1}")
    print("PASS: all level margins and retained coefficient > .9848.")


if __name__ == "__main__":
    main()
