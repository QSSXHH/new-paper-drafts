"""Exact budget and opened-congruence checks for the relative low nested proof."""

from fractions import Fraction
from math import gcd, lcm


def frac(value):
    return Fraction(value)


def check_exponents():
    a_min, a_max = frac(".0009"), frac(".1687")
    kappa_min = frac(".333")
    join_min, delta_select = frac(".9999"), frac(".0001")
    u0, u, delta = frac(".000005"), frac(".000002"), frac(".000000002")
    cutoff = frac(".0000000002")
    zeta = delta / 100
    low_sample = frac(".000016")
    short_open = delta_select - u0
    gamma_orig_max = a_max - delta_select
    choose_zero_below = (join_min - a_max - delta_select) / 2
    g_max = u0 / 2
    beta_eff_min = min(kappa_min, choose_zero_below - gamma_orig_max) - g_max
    w_min = 2 * beta_eff_min + u0 - g_max
    opposing_gap = min(
        2 * kappa_min + u0 - 5 * g_max,
        2 * choose_zero_below - 4 * gamma_orig_max + u0 - 5 * g_max,
    )
    assert choose_zero_below == frac(".41555")
    assert beta_eff_min > frac(".2469")
    assert w_min > frac(".3") and 2 * beta_eff_min > frac(".49")
    assert opposing_gap > frac(".15")
    assert delta_select > frac(".00005") and short_open > frac(".000045")

    a_ell_max = u / 4
    guard_level = 9 * delta / 20
    high_level = u / 2
    base_discrepancy = u / 16
    margins = {
        "large gcd opens": g_max - 2 * cutoff,
        "diagonal": u0 - 2 * cutoff,
        "ordinary discrepancy after rho squared": base_discrepancy - 2 * cutoff,
        "guard discrepancy after rho squared": 2 * delta / 5 - 2 * cutoff,
        "base rectangles": base_discrepancy - 2 * delta - 2 * cutoff,
        "high conditional replacement": base_discrepancy - 2 * delta - 2 * zeta - 2 * cutoff,
        "early low conditional replacement": frac(".9") * 4 * delta - 3 * delta - 4 * zeta - 2 * cutoff,
        "last conditional replacement": base_discrepancy - 33 * delta - 4 * zeta - 2 * cutoff,
        "guard coefficient below q squared height": delta - zeta - 2 * guard_level,
        "shallow guard rotation": a_min / 2 - 2 * guard_level,
        "deep guard real inverse intervals": frac(".00005") - u - 2 * zeta - guard_level,
        "high real inverse intervals": 2 * u - high_level - 2 * zeta,
        "high simultaneous genuine zero words": 2 * u - zeta,
        "early low first coefficient": frac(".000045") - 5 * u - zeta - 4 * a_ell_max,
        "shallow opposing kernel": frac(".15") - frac(".13") - 2 * a_ell_max - delta - zeta,
        "deep mixed direct comparison": frac(".12") - frac(".04") - 4 * a_ell_max - 2 * delta,
        "deep mixed quadratic denominator": frac(".01") - 3 * a_ell_max - 2 * delta,
        "deep pure W inverse interval": low_sample - 5 * u - a_ell_max - zeta,
        "last grid has many complete columns": delta - zeta - cutoff,
        "square active scale exceeds movements": frac(".00005") - low_sample,
    }
    assert all(margin > 0 for margin in margins.values())
    for name, margin in margins.items():
        print(f"{name}: {margin} ({float(margin):.10g})")
    print(f"effective opposing gap: {opposing_gap}")


def check_crt():
    compatible = incompatible = 0
    for o in range(1, 7):
        for e in range(1, 10):
            for ep in range(1, 10):
                if gcd(o, e * ep) != 1:
                    continue
                k, kp = o * e, o * ep
                common = gcd(e, ep)
                oeffective = o * common
                f, fp = e // common, ep // common
                v = oeffective * f * fp
                assert v == lcm(k, kp)
                for target in (1, 5, 11, 13):
                    if gcd(target, v) != 1:
                        continue
                    for m in range(1, 13):
                        if gcd(m, k) != 1:
                            continue
                        a = (target * pow(m, -1, k)) % k
                        for mp in range(m + 1, 13):
                            if gcd(mp, kp) != 1:
                                continue
                            hits = [r for r in range(a, v, k) if (r * mp - target) % kp == 0]
                            if (mp - m) % oeffective:
                                assert not hits
                                incompatible += 1
                                continue
                            assert len(hits) == 1
                            r = hits[0]
                            h = (mp - m) // oeffective
                            W = f * fp * h
                            assert v * (mp - m) == oeffective**2 * W
                            for shift in (-2, -1, 0, 1, 2):
                                rp = r + v * shift
                                assert (rp * m - target) % k == (rp * mp - target) % kp == 0
                            compatible += 1
    print(f"unit CRT off-diagonal cases: {compatible} compatible, {incompatible} incompatible")


if __name__ == "__main__":
    check_exponents()
    check_crt()
