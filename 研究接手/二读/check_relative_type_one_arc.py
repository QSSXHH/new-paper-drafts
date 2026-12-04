"""Check the fixed-power Type I margins and exact localized shift geometry."""

from collections import Counter, defaultdict
from fractions import Fraction
from pathlib import Path
from runpy import run_path


geometry = run_path(
    str(Path(__file__).with_name("check_arbitrary_word_pointwise.py")),
    run_name="arbitrary_word_geometry",
)
Parameter = geometry["Parameter"]
RelaxedTail = geometry["RelaxedTail"]
depth_for = geometry["depth_for"]
plus = geometry["plus"]
scale = geometry["scale"]
sign = geometry["sign"]
quadratic_floor = geometry["quadratic_floor"]


def power_budget(nu, s, r, zeta, epsilon):
    margins = {
        "Bohr divisor residual": r / 2 - s,
        "carry discrepancy": r - 2 * s - epsilon,
        "progression base discrepancy": 1 - 2 * nu - r - s - zeta - epsilon,
        "progression shift length": 1 - nu - r,
        "first nontruncated denominator": r - s,
        "truncation below target": 1 - nu - r - zeta,
        "diagonal angular mass": r - s,
        "diagonal discrepancy": 1 + r - nu - 2 * s - epsilon,
    }
    assert 2 * nu + 3 * s < 1
    assert all(margin > 0 for margin in margins.values())
    return margins


def shift_checks(period, target, totals):
    alpha = Parameter(period)
    depth = depth_for(alpha.q, target)
    words = [alpha.digits(n, depth) for n in range(target + 1)]
    floors = [alpha.floor_label(n) for n in range(target + 1)]
    for cut in range(2, depth):
        tail = RelaxedTail(alpha, cut)
        angles = [alpha.multiple_fraction(n) for n in range(target + 1)]
        images = [tail.forward(n, floors[n], words[n]) for n in range(target + 1)]
        groups = defaultdict(list)
        for n, (m, fm, prefix, _) in enumerate(images):
            other = target - n
            key = (
                prefix, images[other][2], floors[n] + floors[other],
                floors[n] % tail.g, floors[other] % tail.g,
            )
            groups[key].append((n, m, fm))
        for points in groups.values():
            for i, (n, m, fm) in enumerate(points):
                for other_n, other_m, other_fm in points[i + 1:]:
                    step = other_n - n
                    if step > 100:
                        break
                    old_floor_step = floors[other_n] - floors[n]
                    assert old_floor_step % tail.g == 0
                    theta_step = scale(
                        alpha.multiple_fraction(0), Fraction(step, tail.g)
                    )
                    nearest = quadratic_floor(plus(theta_step, (Fraction(1, 2), 0)),
                                              alpha.rad)
                    assert old_floor_step == nearest * tail.g
                    assert tail.labels(step, old_floor_step) == (
                        other_m - m, other_fm - fm
                    )
                    own_delta = plus(angles[other_n], scale(angles[n], -1))
                    bohr_error = plus(theta_step, (-nearest, 0))
                    assert own_delta == scale(bohr_error, tail.g)
                    assert sign(plus((Fraction(1, 8), 0), bohr_error), alpha.rad) > 0
                    assert sign(plus((Fraction(1, 8), 0), scale(bohr_error, -1)),
                                alpha.rad) > 0
                    totals["paired shifts"] += 1
                    totals["odd cut shifts"] += cut % 2
                    for stop in range(cut + 1, depth + 1):
                        original = tuple(
                            sum(words[u][:stop]) - sum(words[v][:stop])
                            for u, v in ((other_n, n), (target - other_n, target - n))
                        )
                        reduced = tuple(
                            sum(words[u][cut:stop]) - sum(words[v][cut:stop])
                            for u, v in ((other_n, n), (target - other_n, target - n))
                        )
                        assert original == reduced
                        totals["truncated two-leg shift phases"] += 1


def main():
    nu, rho_power, r = map(Fraction, (".499", ".0000000002", ".001"))
    zeta, epsilon = map(Fraction, (".0001", ".0001"))
    for label, value in power_budget(nu, rho_power, r, zeta, epsilon).items():
        print(f"{label}: margin {value} ({float(value):.12g})")
    totals = Counter()
    for period in ((2, 4), (4, 2), (2, 2, 4), (4, 8), (6,)):
        for target in (180, 326, 450, 684, 860):
            shift_checks(period, target, totals)
    for label, count in totals.items():
        assert count > 0
        print(f"{label}: {count}")
    print("All exact power margins and two-word shift identities passed.")


if __name__ == "__main__":
    main()
