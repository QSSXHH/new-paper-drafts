"""Exact exponent margins and physical Fourier steps for the v0.64 inputs."""

from fractions import Fraction as Q
from itertools import product
from math import ceil


def long_type_one_margins():
    level = Q(9998, 10000)
    arc = Q(2, 10**10)
    mass_cost = Q(11, 10**7)
    assert arc / (1 - level) < mass_cost
    delta, shift, scale_loss = Q(1, 1000), Q(1, 100), Q(1, 100)
    for mu, zeta in product((Q(1, 2), Q(2, 3), 1, 5, 100, 4999),
                            (Q(0), Q(1, 100000))):
        trailing = [Q(1, 5), Q(3, 20), Q(1, 2)]
        quarters = ceil(4 * (2 * (mu + 1) - sum(trailing)))
        mother = [Q(1, 4)] * quarters + trailing
        factor = (mu + shift + zeta - delta) / sum(mother)
        assert Q(14, 100) < factor < Q(51, 100)
        widths = [factor * width for width in mother]
        suffix = widths[-1]
        beta_last = widths[-1] + 2 * zeta
        assert (1 - scale_loss) / 2 > delta + beta_last + mass_cost

        for width in reversed(widths[:-1]):
            suffix += width
            largest_b = mu + shift + 2 * zeta
            assert suffix - 4 * width >= Q(7, 1000)
            assert suffix / 4 > (3 * delta + 4 * width + 7 * zeta) / 4 + mass_cost
            assert mu > delta + width + 2 * zeta + mass_cost
            assert (1 - scale_loss) / 4 > delta + width + 2 * zeta + mass_cost
            assert mu + (1 - scale_loss) / 2 > largest_b + delta + width + 2 * zeta + mass_cost
        assert (delta - zeta) / 4 > mass_cost
    print("Long Type I: 12 exact scale families, including the 0.9998 endpoint range.")


def high_detector_margins():
    # Coefficients for u=(1-eta)/100. The smallest D in the
    # large quadratic branch has log_T(D)=u.
    tested_coefficient = 1 + 2 * Q(1, 8)
    dirichlet_height = Q(3, 2)
    assert dirichlet_height - tested_coefficient == Q(1, 4)
    assert 2 - dirichlet_height == Q(1, 2)
    assert 3 - (2 + Q(1, 8)) > Q(1, 16)
    assert 3 - (Q(1, 2) + 1 + Q(1, 100)) > Q(1, 16)
    print("High detector: exact pure quadratic and pure error margins passed.")


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def mul(n, a):
    return n * a[0], n * a[1]


def check_steps():
    count = opposing = 0
    g = 2
    # (p_b,q_b),(p_{b-1},q_{b-1}) for the even period [2,4].
    convergents = [(0, 1), (1, 2)]
    for i in range(2, 9):
        cap = 4 if i % 2 == 0 else 2
        convergents.append(add(mul(cap, convergents[-1]), convergents[-2]))
    # A pair represents constant + coefficient*theta, theta=alpha/g.
    for b, d, m, r, edge, readout in product(
        range(2, 9), (1, 7, 23), (11, 61), (1, 5, 17),
        ((0, 0), (1, -2), (-4, 3)), ((1, -1), (-3, 3), (1, 2), (0, 0)),
    ):
        h1, h2 = edge
        ell1, ell2 = readout
        hb = add(mul(h1, (-convergents[b][0], g * convergents[b][1])),
                 mul(h2, (-convergents[b - 1][0], g * convergents[b - 1][1])))
        theta = 0, 1
        omega = add(hb, mul(ell1 + ell2, theta))
        expected = add(mul(d * m, omega), mul(d * d * r * ell2, theta))

        def phase(h):
            p = 1 + 13 * d + d * h
            n1, n2 = p * m, p * (m + d * r)
            return add(mul(n1, hb), mul(ell1 * (n1 + 1) + ell2 * (n2 + 1), theta))

        for start in (-2, 0, 3):
            assert add(phase(start + 1), mul(-1, phase(start))) == expected
            count += 1
            if h1 == h2 == 0 and ell1 + ell2 == 0 and ell2 != 0:
                assert expected == (0, d * d * r * ell2)
                opposing += 1
    print(f"{count} exact Fourier steps passed, including {opposing} pure opposing-angle cases.")


if __name__ == "__main__":
    long_type_one_margins()
    high_detector_margins()
    check_steps()

