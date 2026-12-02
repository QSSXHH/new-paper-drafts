"""Exact checks of the rational-phase fibre and Burgess exponent margins.

Run with python -I check_chen_metric_rational_boundary.py.
"""

from collections import Counter
from fractions import Fraction
from math import gcd


def require(condition, context):
    if not condition:
        raise AssertionError(context)


def check_unit_layers():
    layers = 0
    identities = 0
    for Q in (24, 36, 45, 60, 81, 128, 162, 175, 192, 225):
        for g in range(1, Q + 1):
            if Q % g:
                continue
            reduced_modulus = Q // g
            multipliers = [J for J in range(Q) if gcd(J, Q) == g]
            for d in range(1, reduced_modulus + 1):
                if reduced_modulus % d:
                    continue
                q = reduced_modulus // d
                units = {u for u in range(q) if gcd(u, q) == 1}
                projected = Counter((J // g) % q for J in multipliers)
                require(
                    set(projected) == units and len(set(projected.values())) == 1,
                    (Q, g, d, projected),
                )
                layers += 1
                for n in range(1, Q):
                    if gcd(n, reduced_modulus) != d:
                        continue
                    for J in multipliers:
                        original = Fraction((n * J) % Q, Q)
                        reduced = Fraction(((n // d) * (J // g)) % q, q)
                        require(original == reduced, (Q, g, d, n, J))
                        identities += 1
    return layers, identities


def burgess_parameters(beta):
    room = 3 - 4 * beta
    k = max(2, room.denominator // room.numerator + 1)
    primitive_gap = (1 - beta) / k - Fraction(k + 1, 4 * k * k)
    require(primitive_gap > 0, (beta, k, primitive_gap))

    eta = min(primitive_gap * k / 12, (1 - beta) / 10)
    good_factor_gap = primitive_gap - 3 * eta / k
    bad_factor_gap = 1 - beta - 3 * eta
    zeta = min(good_factor_gap, bad_factor_gap) / 4
    delta = zeta / 4
    rho = min(delta, eta, zeta - delta, 1 - beta - eta) / 8
    probability_gap = min(
        eta, 2 * eta / 3, eta - rho, 1 - beta - eta - rho,
        2 * (zeta - delta - rho),
    )
    omega = probability_gap / 2
    require(min(eta, zeta, delta, rho, omega) > 0, (beta, k))
    return k, eta, zeta, rho, omega


def main():
    layers, identities = check_unit_layers()
    require((layers, identities) == (372, 173672), (layers, identities))
    print("Metric rational-boundary fibre and Burgess margins")
    print("Command: python -I check_chen_metric_rational_boundary.py")
    print("Exact unit-layer projection cases:", layers)
    print("Exact product equalities:", identities)
    for beta in map(Fraction, ("1/2", "3/5", "7/10", "37/50", "749/1000")):
        k, eta, zeta, rho, omega = burgess_parameters(beta)
        print(f"beta={beta}, k={k}, eta={eta}, zeta={zeta}, rho={rho}, omega={omega}")
    print("Result: PASS")


if __name__ == "__main__":
    main()
