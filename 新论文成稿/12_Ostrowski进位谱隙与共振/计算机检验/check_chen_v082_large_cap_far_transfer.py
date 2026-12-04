"""Exact budgets and true mask/CRT checks for the v0.82 far transfer."""

from collections import Counter
from fractions import Fraction as F
from math import ceil, gcd


def continuants(h, length):
    q, p = [1], [0]
    previous_q, previous_p = 0, 1
    for _ in range(length):
        q.append(h * q[-1] + previous_q)
        p.append(h * p[-1] + previous_p)
        previous_q, previous_p = q[-2], p[-2]
    return q, p


def static_margins(counts):
    smax = 10**10
    first_cutoff = F("0.0000000006")
    zeta_max_fraction = F(1, 100)
    epsilon = F("0.000001")
    delta_unit = (1 - F(".99981")) / 100000
    delta_nested = F(".00008") / 100000
    assert F(".33199") * (F(".99981") - F(".9998")) > epsilon
    assert F(".00009") - epsilon > F(".00008")
    assert max(map(F, (".9994", ".9995", ".9951"))) + epsilon < F(".9998")
    assert F(".33199") * delta_unit == F("0.000000000630781")
    assert min(F(".1"), F(".0002") * F(".001"),
               F(".33199") * delta_unit, delta_nested) > first_cutoff
    assert min(F(".33199") * delta_unit / 6, delta_nested / 6) > F("0.0000000001")
    for delta in (delta_unit, delta_nested):
        u, a_star = 1000 * delta, delta / 6
        zeta = delta * zeta_max_fraction
        guard = 2 * delta / 5 - 2 * a_star
        early = F(9, 10) * 4 * delta - delta - 2 * delta - 4 * zeta - 2 * a_star
        last = u / 16 - 33 * delta - 4 * zeta - 2 * a_star
        assert guard == delta / 15 and early == F(17, 75) * delta and last > 0
        assert ceil(3 / delta) + 4 < smax
        counts["exact_unit_or_nested_margin_profiles"] += 1
    d_star = 32 + 12 * (4 * (smax + 2) - 1).bit_length()
    marker_power = 5 * d_star * (smax + 1)
    assert d_star == 464 and marker_power == 23200000002320
    assert F(1, 2) - F(marker_power, 10**14) > F(26, 100)
    print(f"maximal marker power: {marker_power}")
    print(f"first exterior exponent at h <= L^1e-14: {float(F(1, 2) - F(marker_power, 10**14)):.11f}")


def physical_columns(h, a, counts):
    b = a + 2
    q, p = continuants(h, b + 4)
    alpha = F(p[-1], q[-1])
    ea = abs(q[a] * alpha - p[a])
    e_prev = abs(q[b - 1] * alpha - p[b - 1])
    e = abs(q[b] * alpha - p[b])
    width = (e_prev + e) / h
    offset = alpha + (-1)**b * (e_prev - e) / 2
    centers = sorted(((v * alpha + offset) % 1 + sheet) / h
                     for v in range(q[a]) for sheet in range(h))
    assert len(centers) == h * q[a] and ea < F(1, h * q[a])
    gaps = [y - x for x, y in zip(centers, centers[1:] + [centers[0] + 1])]
    ideal_gap = F(1, h * q[a])
    assert all((1 - F(2, h)) * ideal_gap <= x <= (1 + F(2, h)) * ideal_gap for x in gaps)
    assert min(gaps) > width
    counts["exact_physical_column_gaps"] += len(gaps)

    rho = F(1, 4 * q[a - 1])
    expected = h * rho * q[a]
    for left in (F(0), F(1, 17), F(2, 9)):
        right = left + rho
        full = partial = 0
        mass = F(0)
        for center in centers:
            for shift in (-1, 0, 1):
                lo, hi = center + shift - width / 2, center + shift + width / 2
                common = min(hi, right) - max(lo, left)
                if common > 0:
                    mass += common
                    full += common == width
                    partial += common < width
        assert partial <= 2
        assert expected / 3 <= full <= 3 * expected
        assert expected * width / 3 <= mass <= 3 * expected * width
        counts["exact_movement_arc_column_counts"] += 1


def crt(a, modulus_a, b, modulus_b):
    assert gcd(modulus_a, modulus_b) == 1
    return a + modulus_a * ((b - a) * pow(modulus_a, -1, modulus_b) % modulus_b)


def opened_crt(h, prime, counts):
    # Both the prime leg and the v=N-n physical class.
    n, b, o = 202, 1, 35
    e1, e2 = 11 * 13, 11 * 19
    g0 = gcd(e1, e2)
    g = h * prime
    assert gcd(g, o * e1 * e2) == 1 and gcd(b * (n - b), g) == 1
    for physical_class in (b, n - b):
        c1 = crt(physical_class, g, n, o * e1)
        c2 = crt(physical_class, g, n, o * e2)
        common = g * o * g0
        assert (c1 - c2) % common == 0
        for u in range(1, 11):
            m1, m2 = 1, 1 + common * u
            if gcd(m2, g * o * e2) != 1:
                continue
            f1, f2 = e1 // g0, e2 // g0
            r1 = c1 * pow(m1, -1, common * f1) % (common * f1)
            r2 = c2 * pow(m2, -1, common * f2) % (common * f2)
            assert (r2 - r1) % common == 0
            t = ((r2 - r1) // common) * pow(f1, -1, f2) % f2
            r = r1 + common * f1 * t
            v = common * f1 * f2
            for moved in (r, r + v):
                assert moved * m1 % (common * f1) == c1
                assert moved * m2 % (common * f2) == c2
            assert v * (m2 - m1) == common**2 * f1 * f2 * u
            counts["exact_nested_opened_crt_rows"] += 1


def exact_error_recurrence(h, counts):
    q, p = continuants(h, 32)
    for i in range(1, len(q)):
        # Multiplication by alpha sends a+b*alpha to b+(a-h*b)*alpha.
        a, b = -p[i - 1], q[i - 1]
        assert (-b, -a + h * b) == (-p[i], q[i])
        counts["exact_quadratic_error_pairs"] += 1


def main():
    counts = Counter()
    static_margins(counts)
    for h, a in ((4, 3), (7, 3), (13, 3), (31, 2)):
        physical_columns(h, a, counts)
        exact_error_recurrence(h, counts)
    for h in (4, 17, 31):
        for prime in (1009, 1013):
            opened_crt(h, prime, counts)
    for name, count in sorted(counts.items()):
        print(f"{name}: {count}")
    print("All replay inequalities use exact integer or rational arithmetic.")


if __name__ == "__main__":
    main()
