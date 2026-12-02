"""Exact adaptive-core costs and support checks for the true .499 Chen weight."""

from fractions import Fraction as Q
from itertools import product

from check_chen_first_crossing import verify_euler_bound
from recalculate_chen_levels import log_bounds, scaled_ceil, scaled_floor


GAMMA, Y, LEVEL = Q(".082"), Q(".332"), Q(".499")
BETA = Q(".333")
OLD = ((Q(".295"), Q(19, 7500)), (Q(".3325"), Q(1, 38000)))
PARAMETERS = (
    (GAMMA, OLD[0][0], Q(".310"), 9),
    (OLD[0][0], Y, Q(".3327"), 11),
)
GRID = 4096
SCALE = 10**22
REPORT = 10**12


def dickman_upper(last):
    """Upper left-Riemann recurrence for u rho(u) = integral_[u-1,u] rho."""
    values = [SCALE] * (GRID + 1)
    running = SCALE * GRID
    for i in range(GRID + 1, last * GRID + 1):
        value = -(-running // i)
        running += value - values[i - GRID]
        values.append(value)
    return values


def check_costs():
    assert 2 * LEVEL == Q(".998") and Y < BETA
    bounds = dickman_upper(10)
    assert bounds[8 * GRID] == 324142229371658
    assert bounds[10 * GRID] == 278135688821
    total = Q(0)
    for i, (lo, hi, cap, s) in enumerate(PARAMETERS):
        w = (BETA - cap) / s
        assert hi < cap < BETA and w > OLD[i][1]
        assert (BETA - lo) / s < GAMMA and s > 3
        gap = Q(25, 7 * s) * Q(bounds[(s - 1) * GRID], SCALE)
        cost = (2 / LEVEL - 1) * gap * (GAMMA / w)**2 * log_bounds(hi / lo, terms=28)[1]
        total += cost
        print(f"Adaptive cut {i+1}: Dickman upper {bounds[(s-1)*GRID]}/{SCALE}, charge <= {scaled_ceil(cost*REPORT)}/{REPORT}")
    assert total < Q(".000081")
    old_fee = Q(12911 + 1287, 10**12)
    assert total + old_fee < Q(".000082")
    net = Q(".005210087751") - total / 2 - Q(".010") / 2
    assert net > Q(".000170")
    print(f"Total charge <= {scaled_ceil(total*REPORT)}/{REPORT}; net after old .010 criterion >= {scaled_floor(net*REPORT)}/{REPORT}")


def check_new_cells():
    cases = (
        (0, ".240", None, ".0090", ".0091", 21),
        (0, ".190", ".040", ".0090", ".0091", 20),
        (1, ".310", None, ".0018", ".0019", 60),
    )
    width = Q(".0001")
    for index, q, first, lower, upper, count in cases:
        a, b, cap, s = PARAMETERS[index]
        q_min, q_max = Q(q) - width, Q(q) + width
        p_min, p_max = (Q(0), Q(0)) if first is None else (Q(first) - width, Q(first) + width)
        lower, upper = Q(lower), Q(upper)
        assert a < q_min < q_max < b
        assert q_max + p_max < cap
        if first is not None:
            assert (BETA - q_min) / s < p_min < p_max < GAMMA
            assert q_max + 3 * p_max < LEVEL and p_min > upper
        assert OLD[1][1] < lower < upper < (BETA - q_max - p_max) / s
        full_min, full_max = q_min + p_min + count*lower, q_max + p_max + count*upper
        assert BETA < full_min and full_max + 2*upper < LEVEL
        if index == 0:
            assert lower > OLD[0][1]
        else:
            assert q_min > OLD[0][0]
    print("Three newly paid strict exponent cells, including an odd nonempty prefix")


def check_obstruction_cell():
    width = Q(".0001")
    center = tuple(map(Q, (".389", ".220", ".380", ".285", ".066", ".062")))
    sorted_center = sorted(center)
    assert all(b - a > 2*width for a, b in zip(sorted_center, sorted_center[1:]))
    for r, e, ell, q, p1, p2 in product(*[(x-width, x+width) for x in center]):
        j, k = r + e, q + p1 + p2
        assert r > Y and GAMMA < e < q < Y
        assert r > Q(".25") > e and r + Q(".25") < 1
        assert q < OLD[0][0] and GAMMA > p1 > p2 > OLD[0][1] > OLD[1][1]
        assert BETA < k < LEVEL and q + 3*p1 < LEVEL
        assert j + k > Q("1.021")
        _, _, cap, s = PARAMETERS[0]
        assert q < cap and p1 > (BETA - q) / s and q + p1 > cap

        # The quotient contains ell and a factor of size at most X^(1-j-ell).
        small = 1 - j - ell
        assert Q(".0106") < small < Q(".0114")
        assert max(r, e, ell) + small < Q(".402") < k
        assert 1 - r > Q(".5")  # exponent of m in the central n interval
        assert small < Q(".012") < Q(".023") < k - r
        assert 1 - 2*k < Q(".175") < ell

        # Test every assignment of the five period primes. The relaxed test
        # already singles out the original right divisor.
        period = (("r", r), ("e", e), ("q", q), ("p1", p1), ("p2", p2))
        possible = []
        for bits in range(1, (1 << len(period)) - 1):
            right = tuple(item for i, item in enumerate(period) if bits & (1 << i))
            right_exponents = sorted(value for _, value in right)
            if not GAMMA < right_exponents[-1] < Y:
                continue
            if any(value >= GAMMA for value in right_exponents[:-1]) or sum(right_exponents) <= BETA:
                continue
            left_exponents = sorted(value for i, (_, value) in enumerate(period) if not bits & (1 << i))
            if left_exponents[-1] > Q(".25") and sum(left_exponents[:-1]) <= Q(".25"):
                possible.append(tuple(name for name, _ in right))
        assert possible == [("q", "p1", "p2")]
    print("Positive CRT cell after all cuts: period > N^1.021, every split checked")


if __name__ == "__main__":
    verify_euler_bound()
    check_costs()
    check_new_cells()
    check_obstruction_cell()
    print("PASS: new adaptive groups and the absolute-value obstruction")
