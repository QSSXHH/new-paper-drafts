"""Verify the strict exponents and physical slopes in the relative unit square."""

from collections import Counter
from fractions import Fraction
from math import gcd
from pathlib import Path
from runpy import run_path


geometry = run_path(
    str(Path(__file__).with_name("check_arbitrary_word_pointwise.py")),
    run_name="arbitrary_word_geometry",
)
Parameter = geometry["Parameter"]
plus = geometry["plus"]
scale = geometry["scale"]
quadratic_floor = geometry["quadratic_floor"]


def rational_margins():
    eta, short_exponent, target_arc = map(Fraction, (".9998", ".33199", ".0000000001"))
    u = (1 - eta) / 100
    delta = u / 1000
    zeta = delta / 100
    arc = delta / 6
    guard_height = 9 * delta / 20
    high_cutoff = u / 16
    early_cutoff = 9 * 4 * delta / 10
    largest_early_angle = u / 4

    margins = {
        "two-coordinate high discrepancy": high_cutoff - (2 * delta + 2 * zeta + 2 * arc),
        "six-coordinate early discrepancy": early_cutoff - (3 * delta + 4 * zeta + 2 * arc),
        "last direction discrepancy": high_cutoff - (33 * delta + 4 * zeta + 2 * arc),
        "first carry discrepancy": u / 4 - 2 * arc,
        "first diagonal discrepancy": u - 2 * arc,
        "base discrepancy": high_cutoff - (2 * delta + 2 * arc),
        "guard discrepancy": 2 * delta / 5 - 2 * arc,
        "guard no aliased zero": delta - zeta - 2 * guard_height,
        "guard mixed stable approximation": Fraction(1, 2) - u / 2 - 4 * guard_height,
        "opposing high slope Dirichlet lower denominator": 3 * u / 2 - 5 * u / 4,
        "opposing high slope Dirichlet upper denominator": 2 * u - 3 * u / 2,
        "new early-low quadratic branches overlap":
            10 * u - (5 * u + 18 * largest_early_angle + 12 * delta),
        "positive q-row maximum length exponent": 1 - eta - u / 10,
        "effective denominator for last Haar phase": delta - arc,
        "retained arc at the actual short leg": short_exponent * arc - target_arc,
        "original small-prime unit margin": eta * Fraction(".3332") - Fraction(".333"),
        "original full-square unit margin": eta * Fraction(".4992") - Fraction(".499"),
        "original switched margin": eta * (1 - Fraction(".00001")) - Fraction(".998"),
        "top strip of the former nested unit range": eta * Fraction(".49911") - Fraction(".499"),
    }
    assert all(margin > 0 for margin in margins.values())
    return margins


def add_all(*values):
    result = (0, 0)
    for value in values:
        result = plus(result, value)
    return result


def exact_check(period, totals):
    alpha = Parameter(period)
    base_theta = alpha.multiple_fraction(0)
    modulus = gcd(*period)
    theta = scale(base_theta, Fraction(1, modulus))
    for d in range(1, 22):
        a_d = next(a for a in range(1, d + 1) if gcd(a, d) == 1)
        for m in range(35, 61, 4):
            if gcd(m, d) != 1:
                continue
            p0 = (a_d * pow(m, -1, d)) % d if d > 1 else 0
            for r in (1, 3, 5):
                for start in (2, 5):
                    p = p0 + d * start
                    next_p = p + 2 * d
                    n1, n2 = p * m, p * (m + d * r)
                    next_n1, next_n2 = next_p * m, next_p * (m + d * r)
                    assert all(n % d == a_d % d for n in (n1, n2, next_n1, next_n2))
                    totals["same unit row"] += 1
                    for h1, h2, ell1, ell2 in ((0, 0, -3, 3), (1, -2, 3, -3),
                                              (1, 2, -1, 2), (0, 0, 1, 2)):
                        b = 4
                        error_slope = add_all(*(
                            scale(alpha.error(b - index), coefficient)
                            for index, coefficient in enumerate((h1, h2))
                        ))
                        observed = add_all(
                            scale(error_slope, next_n1 - n1),
                            scale(theta, ell1 * (next_n1 - n1)),
                            scale(theta, ell2 * (next_n2 - n2)),
                        )
                        omega = plus(error_slope, scale(theta, ell1 + ell2))
                        slope = plus(scale(omega, d * m), scale(theta, d * d * r * ell2))
                        assert observed == scale(slope, 2)
                        if h1 == h2 == 0 and ell1 + ell2 == 0:
                            assert observed == scale(theta, 2 * d * d * r * ell2)
                            totals["opposing angle slopes"] += 1
                    for vector in ((1, -1, -1, 1, 2, -2), (1, 2, -1, 1, 2, 3)):
                        i1, i2, j1, j2, ell1, ell2 = vector
                        b = 4
                        first_error = add_all(scale(alpha.error(b), i1),
                                              scale(alpha.error(b - 1), i2))
                        second_error = add_all(scale(alpha.error(b), j1),
                                               scale(alpha.error(b - 1), j2))
                        observed = add_all(
                            scale(first_error, next_n1 - n1),
                            scale(second_error, next_n2 - n2),
                            scale(theta, ell1 * (next_n1 - n1)),
                            scale(theta, ell2 * (next_n2 - n2)),
                        )
                        a1 = modulus * ((i1 + j1) * alpha.q[b] +
                                        (i2 + j2) * alpha.q[b - 1]) + ell1 + ell2
                        a2 = modulus * (j1 * alpha.q[b] + j2 * alpha.q[b - 1]) + ell2
                        predicted_mod_one = scale(theta, 2 * (d * m * a1 + d * d * r * a2))
                        residual = plus(observed, scale(predicted_mod_one, -1))
                        assert residual == (quadratic_floor(residual, alpha.rad), 0)
                        totals["early six-coordinate slopes"] += 1


def main():
    for name, margin in rational_margins().items():
        print(f"{name}: {margin} ({float(margin):.12g})")
    totals = Counter()
    for period in ((2,), (2, 4), (4, 8), (2, 2, 4)):
        exact_check(period, totals)
    for name, count in totals.items():
        assert count > 0
        print(f"{name}: {count}")
    print("Exact exponent inequalities and unchanged physical slopes passed.")


if __name__ == "__main__":
    main()
