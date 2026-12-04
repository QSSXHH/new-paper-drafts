"""Check the exact exponent and physical CRT calculations for the thin-arc nested bound."""

from collections import Counter
from fractions import Fraction
from math import gcd, lcm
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


def static_margins():
    epsilon = Fraction(".00009")
    u = epsilon / 100
    delta = u / 1000
    arc = delta / 6
    zeta = delta / 100
    ell = u / 4
    width = delta
    w = Fraction("1.95") * epsilon
    gamma_min = w / 16
    lambda_min = Fraction(".9") * epsilon
    phase_margin = Fraction(".0000000001")

    margins = {
        "actual thin retained arcs": arc - phase_margin,
        "static outer diagonal": epsilon / 10 - 2 * arc,
        "static large common factor": epsilon / 20 - 2 * arc,
        "high-range width": lambda_min - 4 * u,
        "top extra carry displacement": 2 * u - zeta,
        "first short progression below full length": epsilon - u,
        "low progression below full length": epsilon - epsilon / 3,
        "nonzero early mixed rotation": lambda_min - 5 * u - 4 * ell - zeta,
        "first short law normalization": u / 10 - delta - 2 * arc,
        "first carry normalized discrepancy": u / 10 - 2 * arc,
        "base normalization": u / 10 - 2 * delta - 2 * arc,
        "high mask normalization": u / 10 - delta - width - 2 * zeta - 2 * arc,
        "early-low mask normalization":
            9 * 4 * delta / 10 - delta - 2 * width - 4 * zeta - 2 * arc,
        "last-cylinder normalization": u / 10 - 33 * delta - 4 * zeta - 2 * arc,
        "guard normalization": 2 * delta / 5 - 2 * arc,
        "guard no aliased zero": delta - zeta - 2 * (9 * delta / 20),
        "shallow mixed quadratic small outer factor": 3 * w / 8 - 3 * ell - delta,
        "deep mixed quadratic small outer factor": w / 4 - 4 * ell - 2 * delta,
        "deep mixed quadratic upper denominator with large outer factor":
            2 * gamma_min - 7 * ell - 5 * delta,
        "two mixed quadratic bands overlap": 2 * gamma_min - 23 * ell - 17 * delta,
        "pure quadratic Weyl shallow band": gamma_min / 8 - 5 * ell / 2 - delta - zeta / 2,
        "pure quadratic second derivative band":
            gamma_min / 4 - 5 * ell / 2 - delta,
        "pure inverse-interval band": gamma_min / 4 - 3 * ell - delta,
        "pure inverse-interval last band": epsilon / 3 - 5 * u - 2 * ell - zeta,
        "original selected divisor margin": Fraction(".0001") - epsilon,
    }
    assert all(value > 0 for value in margins.values())
    return margins


def support_margins():
    q = Fraction(".300")
    factors = list(map(Fraction, (".060", ".057", ".024", ".023", ".0116", ".0114")))
    width = Fraction(".000001")
    a, b = Fraction(".400"), Fraction(".59997")
    inner = sum(factors[i] for i in (1, 2, 3))
    modulus = q + sum(factors)
    outer = modulus - inner
    chi, sieve_limit, divisor_margin = map(Fraction, (".9999", ".499", ".0001"))
    worst_a = a + width
    worst_outer = outer + 4 * width
    worst_inner = inner + 3 * width
    margins = {
        "full original modulus level": sieve_limit - (modulus + 7 * width),
        "genuine large-period Type II beyond .9998":
            modulus - 7 * width - Fraction(".9998") * worst_a,
        "actual original product below N": 1 - (a + b + 2 * width),
        "actual original product lower cutoff":
            a + b - 2 * width - (1 + chi) / 2,
        "selected inner factor has a genuine positive exponent":
            inner - 3 * width - divisor_margin,
        "selected outer factor below the short leg":
            a - width - worst_outer - divisor_margin,
        "selected nested joint period below the long leg":
            b - width - worst_outer - 2 * worst_inner - divisor_margin,
        "selected cofactor upper short-factor inequality":
            chi - (a + width) - worst_outer - 2 * worst_inner - divisor_margin,
    }
    for i in (0, 2, 4):
        worst_cubic = q + width + sum(factors[j] + width for j in range(i))
        worst_cubic += 3 * (factors[i] + width)
        margins[f"original Rosser odd cubic {i + 1}"] = sieve_limit - worst_cubic
    assert all(factors[i] - factors[i + 1] > 2 * width for i in range(len(factors) - 1))
    assert q > Fraction(".082") and q < Fraction(".332")
    assert factors[0] + width < Fraction(".082")
    assert all(value > 0 for value in margins.values())
    return margins


def combine(a, m, b, n):
    common = gcd(m, n)
    if (b - a) % common:
        return None
    left, right = m // common, n // common
    multiplier = ((b - a) // common * pow(left, -1, right)) % right if right > 1 else 0
    return (a + multiplier * m) % lcm(m, n)


def add_all(*values):
    result = (0, 0)
    for value in values:
        result = plus(result, value)
    return result


def exact_crt(period, totals):
    alpha = Parameter(period)
    cap_gcd = gcd(*period)
    theta = scale(alpha.multiple_fraction(0), Fraction(1, cap_gcd))
    target = 2**80
    for outer in (5, 17, 5 * 17):
        true_outer = outer * cap_gcd
        if gcd(target, outer) != 1:
            continue
        for e, ep in ((7 * 11, 7 * 13), (11 * 13, 7 * 19), (7 * 11, 7 * 11)):
            if gcd(target, e * ep) != 1:
                continue
            common = gcd(e, ep)
            effective_outer = true_outer * common
            first_period, second_period = true_outer * e, true_outer * ep
            v = effective_outer * (e // common) * (ep // common)
            assert v == lcm(first_period, second_period)
            c1 = combine(target % (outer * e), outer * e, 1, cap_gcd)
            c2 = combine(target % (outer * ep), outer * ep, 1, cap_gcd)
            assert c1 % effective_outer == c2 % effective_outer
            for m in range(1, 41):
                if gcd(m, first_period) != 1:
                    continue
                for offset in (0, 1, effective_outer, 2 * effective_outer):
                    mp = m + offset
                    if gcd(mp, second_period) != 1:
                        continue
                    r1 = c1 * pow(m, -1, first_period) % first_period
                    r2 = c2 * pow(mp, -1, second_period) % second_period
                    r = combine(r1, first_period, r2, second_period)
                    assert (r is not None) == (offset % effective_outer == 0)
                    if r is None or offset == 0:
                        continue
                    u_short = offset // effective_outer
                    w = (e // common) * (ep // common) * u_short
                    for frozen_start in (0, 2, 7):
                        points = (r + v * frozen_start, r + v * (frozen_start + 1))
                        n1, n2 = (points[0] * m, points[0] * mp)
                        h1, h2 = (points[1] * m, points[1] * mp)
                        assert n1 % first_period == h1 % first_period == c1
                        assert n2 % second_period == h2 % second_period == c2
                        assert all(n % cap_gcd == 1 for n in (n1, n2, h1, h2))
                        assert n2 - n1 != h2 - h1
                        opposing = scale(theta, ((h2 - h1) - (n2 - n1)))
                        assert opposing == scale(theta, effective_outer**2 * w)
                        totals[f"opposing shifts with gcd {'one' if common == 1 else 'nontrivial'}"] += 1

                        b = 5
                        first_detector = plus(scale(alpha.error(b), 2), alpha.error(b - 1))
                        second_detector = plus(alpha.error(b), scale(alpha.error(b - 1), -3))
                        ell1, ell2 = -2, 5
                        observed = add_all(
                            scale(first_detector, h1 - n1),
                            scale(second_detector, h2 - n2),
                            scale(theta, ell1 * (h1 - n1)),
                            scale(theta, ell2 * (h2 - n2)),
                        )
                        a1 = cap_gcd * (3 * alpha.q[b] - 2 * alpha.q[b - 1]) + ell1 + ell2
                        a2 = cap_gcd * (alpha.q[b] - 3 * alpha.q[b - 1]) + ell2
                        predicted = scale(theta, v * m * a1 + effective_outer**2 * w * a2)
                        residual = plus(observed, scale(predicted, -1))
                        assert residual == (quadratic_floor(residual, alpha.rad), 0)
                        totals["full six-coordinate slopes"] += 1


def main():
    for name, value in (static_margins() | support_margins()).items():
        print(f"{name}: {value} ({float(value):.12g})")
    totals = Counter()
    for period in ((2, 4), (4, 8), (6,), (2, 2, 4)):
        exact_crt(period, totals)
    assert all(value > 0 for value in totals.values())
    assert len(totals) == 3
    for label, count in totals.items():
        print(f"{label}: {count}")
    print("Exact exponents, true Rosser support and joined physical slopes passed.")


if __name__ == "__main__":
    main()
