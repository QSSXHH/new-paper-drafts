"""Rational checks of the arbitrary-order Type I window budgets."""

from fractions import Fraction as F


def limiting_budget(k):
    return F(8, 9) + F(k - 3, 4)


def error_exponents(widths, rho, r, v, delta, zeta):
    b = 1 - v
    suffix = sum(widths)
    yield delta - r / 2
    yield r + 2 * zeta - F(1, 2)
    yield delta + widths[-1] + 2 * zeta - b / 2
    for width in widths[:-1]:
        q_b = delta + suffix + zeta
        yield delta + width + 2 * zeta - rho
        yield delta + width + 2 * zeta - b / 4
        yield delta + width + 2 * zeta - q_b / 4
        yield delta + width + 2 * zeta + q_b - rho - b / 2
        suffix -= width


def check(k, theta):
    budget = limiting_budget(k)
    lower = F(1, 4)
    upper = (max(lower, theta / (1 - theta)) + budget) / 2
    assert lower < upper < budget
    shrink = min(F(1, 100), (budget - upper) / 2)
    vector = [F(1, 4)] * (k - 3) + [
        F(2, 9) * (1 - shrink), F(1, 6) * (1 - shrink), F(1, 2)
    ]
    total = sum(vector)
    assert total > upper
    # The error exponents are affine in rho; test both endpoints.
    for power in range(5, 31):
        r = F(1, 2**power)
        v = r
        delta = r / 4
        zeta = delta / 10
        worst = max(
            x
            for rho in (lower, upper)
            for x in error_exponents(
                [(rho + r + zeta - delta) * width / total for width in vector],
                rho, r, v, delta, zeta,
            )
        )
        if worst < 0:
            print(f"k={k:3d}, U^{k + 3:3d}, theta={theta!s:>6s}, "
                  f"limiting level={budget / (1 + budget)!s:>10s}, "
                  f"worst margin={float(-worst):.10f}")
            return
    raise AssertionError(f"no certified margin at k={k}, theta={theta}")


if __name__ == "__main__":
    assert limiting_budget(5) / (1 + limiting_budget(5)) == F(25, 43)
    assert limiting_budget(23) / (1 + limiting_budget(23)) == F(53, 62)
    assert limiting_budget(24) == F(221, 36)
    assert F(53, 62) > F(427, 500)
    for k, theta in [(3, F(9, 20)), (5, F(29, 50)), (9, F(7, 10)),
                     (23, F(427, 500)), (24, F(6, 7)),
                     (36, F(9, 10)), (410, F(99, 100))]:
        check(k, theta)
    print("All early and final detection exponents have strict rational margins.")
