"""Exact strict margins and support checks for the second cofactor average."""

from fractions import Fraction
from itertools import product
from math import gcd, lcm


def q(text):
    return Fraction(text)


def uniform_margins():
    # All margins in this check are divided by the fixed parameter epsilon.
    rho = q(".001")
    delta = rho / 1000
    zeta = delta / 100
    angle = rho / 4
    guard = delta / 10
    high_angle = rho / 2
    low_sample = Fraction(1, 3)
    a = Fraction(1)
    a_minus_gamma = Fraction(1)
    b_minus_d = Fraction(1)
    first_u = q(".1")
    effective_u = q(".05")
    effective_beta = q(".95")
    split = a_minus_gamma - first_u
    w = 2 * effective_beta + effective_u
    gamma = w / 16  # Minimum for the quadratic tests.
    high_bottom = w + 5 * rho  # The mixed high test also allows gamma = 0.
    dirichlet_high = Fraction(1, 4)
    margins = {
        "diagonal": first_u,
        "large common inner factor": first_u / 2,
        "small common factor retains short displacements": effective_u,
        "low sampling length": b_minus_d - low_sample,
        "high sampling length": b_minus_d - 3 * rho,
        "high carry displacement": 2 * rho - zeta,
        "high window length": split - 4 * rho,
        "shallow guard after square root": a / 4 - 2 * guard,
        "deep guard first real ratio": b_minus_d - rho - 2 * zeta - 2 * guard,
        "deep guard second real ratio": a / 2 - 2 * guard,
        "high pure first ratio": rho - 2 * zeta,
        "high pure second ratio": effective_u + 5 * rho - 2 * high_angle - zeta,
        "perturbed Dirichlet": high_bottom - 2 * dirichlet_high - 4 * high_angle - zeta,
        "high mixed denominator saving": dirichlet_high - 3 * high_angle,
        "nonzero first low slope": split - 5 * rho - 4 * angle - zeta,
        "nested arc cutoff": w - 2 * angle - delta,
        "small outer finite-height bound": 3 * w / 8 - 3 * angle - delta - zeta,
        "small outer overlap of the two bands": w / 8,
        "shallow double height": (gamma / 4 - 3 * angle - 2 * delta - zeta) / 2 - angle,
        "middle upper derivative": (gamma / 2 - 3 * angle - 2 * delta) / 2 - angle,
        "middle lower derivative": gamma / 4 - (angle + zeta) / 2 - angle,
        "quadratic real first ratio": gamma / 4 - 3 * angle - delta,
        "quadratic real second ratio": w / 2 - 2 * angle - zeta,
        "linear real first ratio": w / 4 - 2 * angle,
        "linear real second ratio": low_sample - 5 * rho - 2 * angle - zeta,
        "base rectangles": angle - 2 * delta,
        "high conditional discrepancy": high_angle - 2 * delta - 2 * zeta,
        "early low conditional discrepancy": delta - 4 * zeta,
        "last conditional discrepancy": angle - 33 * delta - 4 * zeta,
        "extra initial shift comparison": (angle - delta - zeta) / 2,
    }
    for name, margin in margins.items():
        assert margin > 0, (name, margin)
        print(f"  {name}: {float(margin):.11f}")
    print(f"PASS: {len(margins)} uniform strict margins in units of epsilon.")


def rosser_and_vaughan():
    centres = tuple(map(q, (".300", ".060", ".057", ".020", ".019", ".014")))
    right_width = q(".00002")
    left_width = q(".0001")
    m, r = q(".325"), q(".675")
    cutoff = q(".005")
    old_outer_low, old_outer_high = q(".3118"), q(".3122")
    outer_prime, inner_primes = centres[0], centres[1:]
    assert min(inner_primes) - right_width > cutoff
    assert centres[0] - right_width > q(".295")
    assert centres[1] - right_width > (q(".333") - (centres[0] - right_width)) / 11
    assert centres[0] + centres[1] - 2 * right_width > q(".3327")
    assert min(inner_primes) - right_width > Fraction(19, 7500)
    assert min(inner_primes) - right_width > Fraction(1, 38000)
    for j in (1, 3, 5):
        odd_prefix = sum(centres[:j]) + 3 * centres[j]
        assert odd_prefix + (j + 3) * right_width < q(".499")
        print(f"  Rosser test {j} centre: {float(odd_prefix):.3f}")
    k_high = sum(centres) + 6 * right_width
    k_low = sum(centres) - 6 * right_width
    assert q(".333") < k_low <= k_high < q(".471")
    assert m + left_width < k_low
    assert r - left_width > q(".472")
    assert m - left_width > q(".055")
    assert q(".055") + q(".472") + q(".471") < 1
    assert q(".0002") + q(".0003") < q(".0008")
    assert q(".471") + q(".0002") < q(".472")
    assert m - left_width - (outer_prime + right_width) > cutoff

    inner_subsets = 0
    for retained in product((0, 1), repeat=len(inner_primes)):
        selected = [p for p, keep in zip(inner_primes, retained) if keep]
        if selected:
            upper_inner = sum(selected) + len(selected) * right_width
            lower_inner = sum(selected) - len(selected) * right_width
            assert lower_inner > cutoff
            assert r - left_width - (outer_prime + right_width + 2 * upper_inner) > cutoff
            assert upper_inner < q(".171")
            inner_subsets += 1
        divisor = outer_prime + sum(selected)
        divisor_width = (1 + len(selected)) * right_width
        assert divisor + divisor_width < old_outer_low or divisor - divisor_width > old_outer_high

    assert sum(inner_primes) + 5 * right_width < old_outer_low
    assert r + left_width - (outer_prime - right_width + 2 * (sum(inner_primes) - 5 * right_width)) < q(".095")
    print(f"PASS: actual signs and all {inner_subsets} nonempty surviving inner products.")
    print("PASS: no divisor in the old outer band and the old low sample is too long.")
    e_high = sum(inner_primes) + 5 * right_width
    k_pair_floor = 2 * k_low - e_high
    assert k_pair_floor == q(".76966")
    assert k_pair_floor > q(".760") + left_width
    assert outer_prime - right_width > q(".240") + left_width
    assert q(".240") - left_width > q(".055")
    assert q(".760") - left_width > q(".472")
    print("PASS: the .240 short-factor box has the exact .76966 period floor.")
    proper_cofactor_high = sum(inner_primes) - min(inner_primes) + 4 * right_width
    assert proper_cofactor_high < q(".15610")
    assert proper_cofactor_high < q(".240") - left_width - q(".002")
    assert proper_cofactor_high + 2 * (outer_prime + right_width) < q(".75614")
    assert q(".75614") < q(".760") - left_width - q(".002")
    print("PASS: all proper conductors in the .240 box satisfy the two-scale margins.")


def opened_scales_and_crt():
    outer, inner, short, long, blocks = 15, 3 * 5 * 11, 30030, 420420, 2
    short_range = Fraction(short, outer * blocks)
    long_range = Fraction(long, outer * inner**2)
    for common_scale in (1, 2, 3, 7, 15, 50, 100):
        effective_outer = outer * common_scale
        effective_inner = Fraction(inner, common_scale)
        effective_short_range = short_range / common_scale
        effective_long_range = long_range * common_scale
        normalization = (
            blocks
            * outer
            * long
            * effective_outer
            * effective_inner**2
            * short
            * effective_short_range
            * effective_long_range
        )
        assert normalization == Fraction((short * long) ** 2, common_scale)
    cases = 0
    for o, e, e_next in ((5, 21, 33), (7, 45, 75), (11, 9, 36), (13, 35, 35)):
        g = gcd(e, e_next)
        period = lcm(o * e, o * e_next)
        assert period == (o * g) * (e // g) * (e_next // g)
        for m, m_next in product((1, 2, 3, 7, 11, 13), (1, 2, 3, 16, 26, 46, 106)):
            count = sum(
                r * m % (o * e) == 1 and r * m_next % (o * e_next) == 1
                for r in range(period)
            )
            compatible = (
                gcd(m, o * e) == 1
                and gcd(m_next, o * e_next) == 1
                and (m_next - m) % (o * g) == 0
            )
            assert count == int(compatible)
            cases += 1
    print(f"PASS: 7 exact 1/G normalizations and {cases} actual CRT compatibility checks.")


if __name__ == "__main__":
    uniform_margins()
    rosser_and_vaughan()
    opened_scales_and_crt()
