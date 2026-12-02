"""Exact finite checks for the plane cover and local-window exponents.

Run with python -I check_chen_plane_cover.py.
"""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt, prod


def require(condition, context):
    if not condition:
        raise AssertionError(context)


def plane_candidates(bounds):
    volume = prod(bounds)
    first, second, third = bounds
    if first * first > volume:
        radii = (0, third, second)
    else:
        scale = 4 * (isqrt(volume - 1) + 1)
        radii = tuple(scale // side for side in bounds)
    # Primitive, oriented normals index distinct homogeneous planes.
    normals = []
    for normal in product(*(range(-size, size + 1) for size in radii)):
        if gcd(*normal) == 1 and next(x for x in normal if x) > 0:
            normals.append(normal)
    return sorted(normals, key=lambda normal: sum(map(abs, normal)))


def check_plane_covers():
    boxes = (
        (2, 2, 2),
        (3, 2, 1),
        (7, 2, 1),
        (4, 3, 2),
        (6, 4, 3),
        (8, 7, 3),
        (12, 7, 3),
        (20, 2, 2),
        (28, 4, 3),
    )
    points = 0
    for bounds in boxes:
        normals = plane_candidates(bounds)
        # With scale <= 8 sqrt(volume), all candidate normals number at
        # most (9/4)^3 * 8^3 sqrt(volume) in the balanced case.
        require(len(normals) ** 2 <= 6000 ** 2 * prod(bounds), (bounds, len(normals)))
        for x, y, z in product(*(range(-side, side + 1) for side in bounds)):
            require(
                any(a * x + b * y + c * z == 0 for a, b, c in normals),
                (bounds, x, y, z),
            )
            points += 1
    return len(boxes), points


def transfer_gaps(beta):
    margin = (Fraction(1, 5) - beta) / 10
    upsilon = nu = beta + margin
    kappa = beta + 2 * margin
    p1 = (1 + beta) / 3
    inside_minor = Fraction(1, 2) + p1 - beta / 2
    outside_minor = 1 - p1 / 2
    require(inside_minor == outside_minor == Fraction(5, 6) - beta / 6, beta)
    return {
        "smoothing": nu - beta,
        "tail cutoff": kappa - nu,
        "diagonal completion": upsilon - beta,
        "low arc multiplicity": 1 - kappa - 3 * upsilon,
        "low level below high": Fraction(1, 3) - upsilon,
        "Vaughan range": Fraction(2, 5) - p1,
        "high-level slope spacing": 1 - kappa - 2 * p1,
        "minor energy": Fraction(1, 3) - 5 * beta / 3,
    }


def base_gaps(beta):
    margin = (Fraction(3, 13) - beta) / 10
    eta = kappa = beta + margin
    return {
        "localization tail": kappa - beta,
        "usual harmonic saving": eta - beta,
        "Vaughan range": Fraction(2, 5) - eta,
        "sparse term with one collision": Fraction(1, 2) - kappa / 2 - eta,
        "sparse term with many collisions": Fraction(3, 2) - 3 * kappa / 2 - 5 * eta,
    }


def check_linear_gaps(formula, endpoint):
    at_zero = formula(Fraction(0))
    at_endpoint = formula(endpoint)
    for name in at_zero:
        require(at_zero[name] > 0, (name, at_zero[name]))
        require(at_endpoint[name] >= 0, (name, at_endpoint[name]))
    # Every gap is affine, so these endpoint comparisons certify
    # strict positivity at every point of the open interval.
    return at_endpoint


def main():
    boxes, points = check_plane_covers()
    transfer = check_linear_gaps(transfer_gaps, Fraction(1, 5))
    base = check_linear_gaps(base_gaps, Fraction(3, 13))
    print("Plane covering for the prime-window and ordinary base estimates")
    print("Command: python -I check_chen_plane_cover.py")
    print("Exact anisotropic boxes covered:", boxes)
    print("Exact integer points checked against plane normals:", points)
    print("Transfer range by affine rational gaps: 0 < beta < 1/5")
    print("At beta=1/5, low-arc multiplicity gap:", transfer["low arc multiplicity"])
    print("At beta=1/5, high-level slope and minor energy gaps:",
          transfer["high-level slope spacing"], transfer["minor energy"])
    print("Localized ordinary base range: 0 < beta < 3/13")
    print("At beta=3/13, many-collision gap:",
          base["sparse term with many collisions"])
    print("Result: PASS")


if __name__ == "__main__":
    main()
