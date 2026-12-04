"""Exact margins and a finite late-marker model for the delayed Haar cutoff."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


root = Path(__file__).resolve().parent
moving = run_path(str(root / "check_moving_tail_gcd_far.py"), run_name="marker_tools")
nested = run_path(str(root / "check_conditioned_nested_high.py"), run_name="support_tools")


def margin_table(u, delta):
    arc = u / 6000
    width = delta / 100
    zeta = delta / 1000
    ell = u / 4
    guard_height = 9 * delta / 20
    angular_save = 9 * u / 40
    return {
        "base rectangle margin": angular_save - 2 * delta,
        "last conditional margin": angular_save - 11 * delta - 4 * zeta,
        "high conditional margin": u / 16 - delta - width - 2 * zeta - 2 * arc,
        "early conditional margin": 9 * (5 * delta / 4) / 10
        - delta - 2 * width - 4 * zeta - 2 * arc,
        "guard relative margin": 2 * delta / 5 - 2 * arc,
        "guard no alias": delta - zeta - 2 * guard_height,
        "movement arc has many columns": delta - zeta - arc,
        "nested initial conditional margin": u / 10 - delta - 2 * arc,
    }


def unit_geometry(u, delta):
    ell, zeta = u / 4, delta / 1000
    guard_height = 9 * delta / 20
    return {
        "opposite angles on small moduli": 99 * u - 2 * u - 2 * ell,
        "opposite angles on medium moduli": 99 * u - 4 * u - 2 * ell,
        "opposite angles via Weyl": (3 * u - 3 * u / 2 - delta) / 2 - ell,
        "distance test outside arc": 99 * u - 2 * ell - delta,
        "ordinary nonzero-sum small modulus": 1 - 4 * ell,
        "ordinary nonzero-sum large modulus": (1 - 2 * ell) / 2 - ell,
        "guard shallow averaged m": F(1, 4) - 2 * guard_height,
        "guard shallow small d": F(1, 2) - 9 * guard_height / 2,
        "guard deep pure top": 99 * u - 2 * zeta - 2 * guard_height,
        "guard deep pure bottom": 50 * u - 2 * guard_height,
        "guard deep mixed Dirichlet": u / 4 - 3 * guard_height,
        "guard opposite-angle height": u / 16 - guard_height,
        "two-word high shift carry": u - zeta,
        "nonzero first low label": 94 * u - zeta,
        "small x low label": 1 - 20 * u - 15 * u / 2 - zeta,
        "pure low first and middle overlap": u / 2 - 2 * delta,
        "pure low middle and deep overlap": 2 * u,
        "pure low Weyl": (3 * u / 2 - 2 * ell - delta - zeta) / 2 - ell,
        "pure low second derivative bottom": 2 * u + 2 * delta
        - (u + 4 * ell + delta - zeta),
        "pure low second derivative top": u - 3 * ell - zeta,
        "pure low inverse real upper": u - 2 * ell,
        "pure low inverse real lower": 94 * u - 2 * ell - zeta,
        "mixed quadratic bands overlap": 5 * u - 18 * ell - 12 * delta,
        "mixed quadratic deep upper denominator": 9 * u - 6 * ell - 4 * delta,
    }


def nested_geometry(u, delta):
    epsilon = 100 * u
    ell, zeta = u / 4, delta / 1000
    guard_height = 9 * delta / 20
    w = 194 * u
    gamma = w / 16
    return {
        "opposite ordinary angles shallow": 7 * w / 8 - 3 * ell - delta,
        "opposite ordinary angles large outer": 2 * gamma - 7 * ell - 4 * delta,
        "distance tests off arc": min(epsilon / 3, w) - 2 * ell - delta,
        "nested conditional initial shift": epsilon - u,
        "nested diagonal angular loss": epsilon / 20 - 2 * u / 6000,
        "nonzero first early label": 9 * epsilon / 10 - 5 * u - 4 * ell - zeta,
        "shallow guard square root": epsilon / 4 - 2 * guard_height,
        "deep guard pure top": epsilon - u - 2 * zeta - 2 * guard_height,
        "deep guard pure bottom": epsilon / 2 - 2 * guard_height,
        "deep guard mixed Dirichlet": epsilon / 4 - 3 * guard_height,
        "top high-detector pure margin": 2 * u - u / 4 - 2 * zeta,
        "top second-leg shift carry": 2 * u - zeta,
        "pure low Weyl": gamma / 8 - 5 * ell / 2 - delta - zeta / 2,
        "pure low second derivative upper": gamma / 4 - 5 * ell / 2 - delta,
        "pure low second derivative lower": gamma / 4 - 3 * ell / 2 - zeta / 2,
        "pure low first inverse interval": gamma / 4 - 3 * ell - delta,
        "pure low second inverse interval": w / 2 - 2 * ell - zeta,
        "pure low deep interval lower": w / 4 - 2 * ell,
        "pure low deep interval upper": epsilon / 3 - 5 * u - 2 * ell - zeta,
        "pure low two shallow and deep ranges overlap": w / 8,
        "mixed small outer and shallow": 3 * w / 8 - 3 * ell - delta,
        "mixed small outer and deep": w / 4 - 4 * ell - 2 * delta,
        "mixed large outer bands overlap": 2 * gamma - 23 * ell - 17 * delta,
    }


def check_arithmetic_ranges(unit_u, nested_u):
    eta, epsilon, arc = F(".9998"), F(".00009"), F("1e-10")
    cutoff = F("1.3e-8")
    unit_high = F(".33199") * unit_u / 50
    nested_high = nested_u / 50
    assert F("6e-10") < cutoff < min(unit_high, nested_high, F(".1"), F("2e-7"))
    assert F(".33199") * unit_u / 6000 > arc
    assert nested_u / 6000 > arc
    assert eta * F(".3332") > F(".333")
    assert eta * F(".4992") > F(".499")
    assert eta * F(".49911") > F(".499")
    assert eta * (1 - F("1e-5")) > F(".998")
    assert (1 - F("1e-5")) * F(".332") > F(".33199")
    assert F(".0001") > epsilon
    margins = nested["support_margins"]()
    print("Actual unit and nested exponents:", unit_high, nested_high)
    print("Uniform delayed exponent:", cutoff)
    print("Least original true-Rosser support margin in retained test:", min(margins.values()))


def index_at_power(denominators, target, power):
    threshold = target**power.numerator
    return next(i for i, q in enumerate(denominators) if q**power.denominator >= threshold)


def check_late_example():
    c = 10**9
    log_ratio_upper = F(13, 8) * F(11, 10)
    assert 3**8 < 2**13
    assert 1 / (c + log_ratio_upper) > F(".9e-9")
    assert 2 * log_ratio_upper / c < F("4e-9")
    assert F("6e-10") < F(".9e-9") < F("4e-9") < F("1.3e-8")

    # A finite rescaling tests the exact cut and the marked-word algorithm.
    j, length, multiplier = 5, 250, 20
    split = j + length
    caps = (1,) * j + (2,) * length + (1,) * (multiplier * length)
    denominators, _ = moving["continuants"](caps)
    target = (denominators[-1] - 1) // 2 * 2
    earlier = index_at_power(denominators, target, F(1, 50))
    later = index_at_power(denominators, target, F(1, 5))
    assert j < earlier < split < later
    assert moving["local_certificate"](caps, j + 1, earlier, 1, 5, 116) == 0
    assert moving["local_certificate"](caps, j + 1, later, 1, 5, 116) > 0
    print("Exact finite late-marker cut indices:", earlier, split, later)
    print("Infinite-stage late-marker exponent comparisons passed.")


def main():
    unit_u, nested_u = F(".000002"), F(".0000009")
    for name, u, geometry in (("unit", unit_u, unit_geometry),
                              ("nested", nested_u, nested_geometry)):
        for ratio in (F(1, 200), F(1, 50)):
            delta = u * ratio
            margins = margin_table(u, delta) | geometry(u, delta)
            assert all(value > 0 for value in margins.values()), margins
            worst = min(margins, key=margins.get)
            print(f"{name}, delta/u={ratio}: {len(margins)} positive margins")
            print(f"  least margin {margins[worst]} ({worst})")
    check_arithmetic_ranges(unit_u, nested_u)
    check_late_example()


if __name__ == "__main__":
    main()
