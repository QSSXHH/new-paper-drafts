"""Check integer fibres, real arc witnesses and transfer exponents exactly.

Run with python -I check_chen_rank_packing.py.
The real checks use rational arithmetic in Q(sqrt(2)).
"""

from fractions import Fraction
from math import gcd


def require(condition, context):
    if not condition:
        raise AssertionError(context)


def check_rational_lines():
    checks = 0
    for m in range(2, 25):
        for a in range(m):
            for b in range(m):
                if gcd(a, b, m) != 1:
                    continue
                residues = {}
                for h in range(2 * m):
                    numerator = a * h + b
                    q = Fraction(numerator, m).denominator
                    step = m // q
                    context = (a, b, m, h, q)
                    require(m % q == 0 and numerator % step == 0, context)
                    require(gcd(a, step) == 1, context)
                    require(residues.setdefault(q, h % step) == h % step, context)
                    checks += 1
    return checks


def check_integer_fibres():
    checks = 0
    for q0 in range(1, 9):
        for n0 in range(-12, 13):
            for q1 in range(-5, 6):
                for n1 in range(-7, 8):
                    determinant = q1 * n0 - n1 * q0
                    ratios = set()
                    denominators = set()
                    for t in range(-5, 6):
                        q = q0 + t * q1
                        n = n0 + t * n1
                        if q <= 0 or n % q:
                            continue
                        context = (q0, n0, q1, n1, t)
                        if q1:
                            require(determinant % q == 0, context)
                            require(q not in denominators, context)
                        else:
                            require(q == q0, context)
                        denominators.add(q)
                        ratios.add(n // q)
                        checks += 1
                    if q1 and determinant == 0:
                        require(len(ratios) <= 1, (q0, n0, q1, n1))
    return checks


def sign(a):
    return (a > 0) - (a < 0)


def sqrt2_sign(a, b):
    """Return the sign of a + b sqrt(2) without approximation."""
    if b == 0:
        return sign(a)
    if a == 0 or sign(a) == sign(b):
        return sign(b)
    return sign(a) * sign(a * a - 2 * b * b)


def determinant(rows):
    (x, y, z), (a, b, c), (u, v, w) = rows
    return x * (b * w - c * v) - y * (a * w - c * u) + z * (a * v - b * u)


def check_real_witnesses():
    # Each triple stores (h, q, a) for an arc at a/q.
    # x = a0/q0 - h0 (sqrt(2) - 1) for its specified centre.
    cases = (
        (50, 12, (6, 89, 224), ((2, 50, 43), (6, 89, 224), (9, 79, 297)), -1),
        (70, 15, (0, 99, 1), ((0, 99, 1), (8, 105, 349), (14, 110, 639)), 0),
    )
    determinants = []
    for Q, H, centre, hits, expected in cases:
        h0, q0, a0 = centre
        radius = Fraction(1, 20 * H * Q)
        # For this angle, n ||n theta|| > 1/4. Two hits with a
        # shared q < 2Q would require 2*radius >= 1/(8HQ).
        require(2 * radius < Fraction(1, 8 * H * Q), (Q, H))
        for h, q, a in hits:
            b = q * (h - h0)
            c = Fraction(q * a0, q0) - a - b
            require(0 <= h < H and Q <= q < 2 * Q and gcd(a, q) == 1, (h, q, a))
            require(sqrt2_sign(radius - c, -b) >= 0, (h, q, a, "upper"))
            require(sqrt2_sign(radius + c, b) >= 0, (h, q, a, "lower"))
        det = determinant([(q, h * q, a) for h, q, a in hits])
        require(det == expected, (det, expected))
        determinants.append(det)
    return tuple(determinants)


def exponent_gaps(beta, tau, upsilon, kappa, nu):
    p1 = Fraction(1, 3) + beta / 6
    return {
        "smoothing": nu - beta,
        "frequency cutoff": kappa - nu,
        "frequency range": 1 - kappa,
        "diagonal energy": upsilon - beta,
        "low-arc range": Fraction(1, 3) - upsilon,
        "low-arc separation": 1 - tau * kappa - (2 * tau + 2) * upsilon,
        "lattice packing": 1 - tau * kappa - (tau + 1) * p1,
        "rotation discrepancy": 1 / tau - beta,
        "Vaughan range": Fraction(2, 5) - p1,
        "shifted minor energy": Fraction(1, 3) - 11 * beta / 6,
    }


def check_exponents():
    beta_max = Fraction(2, 11)
    endpoint_gaps = {}
    for tau in (Fraction(1), Fraction(7, 6)):
        for beta in (Fraction(0), beta_max):
            if tau == 1:
                upsilon = Fraction(1, 5)
                kappa = Fraction(19, 100)
                nu = Fraction(37, 200)
            else:
                room = (beta_max - beta) / 10
                upsilon = nu = beta + room
                kappa = beta + 2 * room
            gaps = exponent_gaps(beta, tau, upsilon, kappa, nu)
            # The gaps are affine in beta. Strict positivity at zero
            # and nonnegativity at beta_max certify the open range.
            for name, gap in gaps.items():
                require(gap > 0 if beta == 0 else gap >= 0, (tau, beta, name, gap))
            if beta == beta_max:
                endpoint_gaps[tau] = gaps
    return endpoint_gaps


def main():
    lines = check_rational_lines()
    fibres = check_integer_fibres()
    witness_determinants = check_real_witnesses()
    endpoint_gaps = check_exponents()
    print("Lattice packing for shorter Goldbach windows")
    print("Command: python -I check_chen_rank_packing.py")
    print("Rational-line residue checks:", lines)
    print("Integer-fibre divisor checks:", fibres)
    print("Real quadratic arc witnesses, exact determinants:", *witness_determinants)
    print("Open exponent range certified by rational inequalities: 0 < beta < 2/11")
    for tau, gaps in endpoint_gaps.items():
        print(
            f"At beta=2/11, tau={tau}, separation and packing gaps:",
            gaps["low-arc separation"],
            gaps["lattice packing"],
        )
    print("Result: PASS")


if __name__ == "__main__":
    main()
