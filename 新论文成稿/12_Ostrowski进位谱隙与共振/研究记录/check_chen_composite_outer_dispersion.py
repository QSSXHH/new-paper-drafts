"""Exact exponent and CRT checks for the composite outer-factor section."""

from fractions import Fraction
from itertools import product
from math import gcd, lcm


def rational(text):
    return Fraction(text)


def pair(low, high):
    return rational(low), rational(high)


def vertices_a():
    return tuple(
        product(
            pair(".3248", ".3252"),
            pair(".6748", ".6752"),
            pair(".3118", ".3122"),
            pair(".0155", ".0552"),
        )
    )


def vertices_b():
    a_min, a_max = pair(".3696", ".4012")
    b_endpoints = pair(".5978", ".6304")
    gamma_min, gamma_max = pair(".3456", ".3772")
    beta_min, beta_max = pair(".0448", ".0642")
    k_min, k_max = pair(".4098", ".4322")
    separation = rational(".0026")
    breakpoints = {gamma_min, gamma_max, a_min - separation, a_max - separation}
    breakpoints.update(
        k - beta for k, beta in product((k_min, k_max), (beta_min, beta_max))
    )
    vertices = set()
    for gamma in breakpoints:
        if not gamma_min <= gamma <= gamma_max:
            continue
        a_low = max(a_min, gamma + separation)
        beta_low = max(beta_min, k_min - gamma)
        beta_high = min(beta_max, k_max - gamma)
        if a_low <= a_max and beta_low <= beta_high:
            for a, b, beta in product(
                (a_low, a_max), b_endpoints, (beta_low, beta_high)
            ):
                vertices.add((a, b, gamma, beta))
    return sorted(vertices)


def margins(a, b, gamma, beta):
    split = (a - gamma) / 2
    depth = gamma + 2 * beta
    high_bottom = a + depth - split / 2
    low_length = rational(".095")
    rho = rational(".00004")
    delta = rho / 1000
    zeta = delta / 100
    angular = rho / 4
    guard_height = delta / 10
    quadratic_high = 2 * beta + split
    quadratic_low = 2 * beta

    return {
        "initial diagonal and u-count": split,
        "long progression minus low sample": b - depth - low_length,
        "high mask carry margin": split / 2 - 3 * rho - zeta,
        "shallow guard rotation": (a + depth - rational(".5")) / 2 - 2 * guard_height,
        "deep guard first real ratio": b - depth - rho - 2 * zeta - 2 * guard_height,
        "deep guard second real ratio": rational(".5") - depth - 2 * guard_height,
        "nonzero first slope in early low mask": split / 2 - 4 * angular - zeta,
        "quadratic Weyl margin": (
            (gamma - quadratic_high - rational(".18") - 2 * angular - delta - zeta) / 2
            - angular
        ),
        "middle quadratic upper derivative": (
            (rational(".17") - quadratic_high - 2 * angular - delta) / 2 - angular
        ),
        "middle quadratic lower derivative": (
            gamma + (quadratic_low - rational(".55") - angular - zeta) / 2 - angular
        ),
        "real quadratic first ratio": (
            rational(".54") - gamma - quadratic_high - 2 * angular
        ),
        "real quadratic second ratio": (
            low_length + 2 * gamma + quadratic_low - high_bottom - 2 * angular - zeta
        ),
        "high perturbed Dirichlet": high_bottom - rational(".5") - 2 * rho - zeta,
        "high pure first ratio": rho - 2 * zeta,
        "high pure second ratio": high_bottom - depth - rho - zeta,
        "base rectangles": angular - 2 * delta,
        "early low conditioning": delta - 4 * zeta,
        "last direction conditioning": angular - 33 * delta - 4 * zeta,
        "extra initial comparison": (angular - delta - zeta) / 2,
    }


def verify_exponents():
    sets = {"A": vertices_a(), "B": vertices_b()}
    for name, vertices in sets.items():
        samples = [margins(*vertex) for vertex in vertices]
        worst = {key: min(sample[key] for sample in samples) for key in samples[0]}
        if min(worst.values()) <= 0:
            raise AssertionError((name, worst))
        print(f"Range {name}, {len(vertices)} rational vertices")
        for key, value in worst.items():
            print(f"  {key}: {float(value):.11f}")

    upper_edge_short = rational(".380")
    upper_edge_proper = rational(".300") + rational(".077")
    assert rational(".995") * rational(".3798") > upper_edge_proper
    assert upper_edge_short - upper_edge_proper > rational(".0026")
    assert rational(".045") > rational(".0278") + rational(".001")

    q, p1, p2, p3, p4 = map(rational, (".250", ".062", ".020", ".019", ".016"))
    width = rational(".00004")
    assert q + 3 * p1 + 4 * width < rational(".499")
    assert q + p1 + p2 + 3 * p3 + 6 * width < rational(".499")
    assert sum((q, p1, p2, p3, p4)) - 5 * width > rational(".333")
    assert q + p1 - 2 * width > rational(".310")
    assert p1 - width > (rational(".333") - (q - width)) / 9
    assert p4 - width > Fraction(19, 7500)
    assert p4 - width > Fraction(1, 38000)
    for remaining in ((p2,), (p3,), (p4,), (p2, p3), (p2, p4), (p3, p4), (p2, p3, p4)):
        assert sum(remaining) - len(remaining) * width > rational(".0155")
        assert sum(remaining) + len(remaining) * width < rational(".0552")
    print("PASS: strict upper-edge and actual Rosser support checks.")


def verify_crt():
    cases = 0
    for outer, first, second in ((15, 7, 11), (15, 49, 77), (21, 55, 65), (35, 9, 9)):
        common = gcd(first, second)
        assert gcd(outer, first * second) == 1
        period = outer * lcm(first, second)
        for m, m_next in product(range(1, 18), (1, 2, 8, 16, 53, 106)):
            target = 1
            first_modulus, second_modulus = outer * first, outer * second
            count = sum(
                (r * m - target) % first_modulus == 0
                and (r * m_next - target) % second_modulus == 0
                for r in range(period)
            )
            predicted = (
                gcd(m, first_modulus) == 1
                and gcd(m_next, second_modulus) == 1
                and (m_next - m) % (outer * common) == 0
            )
            assert count == int(predicted)
            cases += 1
    print(f"PASS: {cases} exact compatible/incompatible opened CRT checks.")


if __name__ == "__main__":
    verify_exponents()
    verify_crt()
