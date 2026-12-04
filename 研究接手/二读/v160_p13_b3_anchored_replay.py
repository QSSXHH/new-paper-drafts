"""Integer checks for the separated mask and the old trimming obstruction."""

from fractions import Fraction as F
from math import ceil, gcd


def left_half_window(nu, log_length):
    block = 3 * (nu // log_length + 1)
    mu = (8 * nu) // (8 * block + 1)
    return nu - block * mu


def original_trim_failure():
    k = 10**11
    mask = 997 * k // 1000
    top = mask + 2
    shift = k // 1000
    anchor = mask - shift
    nu = 3 * k // 5
    moved_log = top - anchor
    left = left_half_window(nu, moved_log)
    right = ceil(F(left, 48))
    assert left + right < shift // 20

    # Exact binary word: every position switches except in this constant run.
    # Its digit can be set to one by a single change below the anchor zone.
    start, end = anchor - left, anchor + right
    assert end < mask
    # The least suffix density occurs at the first complete run in the suffix.
    minimum = F(mask - end, mask - start)
    assert minimum > F(19, 20)
    print(f"old shift: left width / shift={float(F(left, shift)):.8f}")
    print(f"old shift: actual moved window can be constant at suffix density {float(minimum):.8f}")


def separated_parameters():
    eps = F(1, 20_000)
    c0 = 4 * eps
    xi = 4 * eps
    small = min(c0, xi) / 16
    upper_ratio = 4 / small
    j_i = ceil(3 * upper_ratio + 5)
    radius = min(c0 / 8, eps**2 / 40_000, small / (64 * (j_i + 2)))
    k = 10**36
    top = ceil((1 - 5 * eps) * k)
    tested = 0
    for mask in (ceil(c0 * k), int(F(399, 400) * k)):
        assert top - mask >= xi * k
        for s in (radius / 128, radius / 20, radius / 3):
            anchor = mask - int(s * k / 4)
            layer_start = mask - int(radius * k / 2)
            regular_large = (
                (ceil(4 * small * k), ceil(4 * small * k)),
                (mask - 3, mask - 3),
            )
            reduced_large = tuple(
                (outer, residue)
                for outer in (mask, int(top - xi * k / 2))
                for residue in (ceil(mask - small * k), anchor, mask)
                if outer >= mask - 2
            )
            for outer, nu in regular_large + reduced_large:
                t = max(0, anchor - nu)
                log_length = top - outer - t
                left = left_half_window(nu, log_length)
                assert log_length >= small * k
                assert left >= radius * k
                effective = nu + t
                assert effective - left <= layer_start
                assert effective >= anchor
                assert effective <= mask
                if t:
                    eta = s / 16
                    block = 3 * (nu // log_length + 1)
                    right = int(eta * left / (48 * block * (1 + upper_ratio)))
                    assert effective + right < mask
                tested += 1
    print(f"separated mask: {tested} exact combinations of ordinary and reduced shells")


def divisor_count(n):
    product = 1
    p = 2
    while p * p <= n:
        power = 0
        while n % p == 0:
            power += 1
            n //= p
        product *= power + 1
        p += 1
    return product * (2 if n > 1 else 1)


def complete_period_average():
    cases = 0
    for q in (2, 3, 6, 10):
        for k in range(2, 10):
            h = q**k
            for d in range(1, 201):
                assert sum(gcd(x, h) for x in range(d, 2 * d)) <= 3 * d * divisor_count(h)
                cases += 1
    print(f"complete-period gcd average: {cases} exact check cases")


if __name__ == "__main__":
    original_trim_failure()
    separated_parameters()
    complete_period_average()
