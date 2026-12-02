"""Exact checks for the upper-edge fourth and fifth Chen first crossings."""

from fractions import Fraction as Q
from math import prod

from check_chen_first_crossing import (
    EARLY_STOP,
    GAMMA,
    LEVEL,
    START,
    THRESHOLD,
    coefficient,
    first_crossing,
    subsets,
    verify_euler_bound,
)


U_LO = Q(".252")
U_HI = Q(".330")
GAP = LEVEL - THRESHOLD
EVEN_EDGE = (LEVEL + THRESHOLD) / 2
ODD_EDGE = (LEVEL + 2 * THRESHOLD) / 3
EVEN_WIDTH = EVEN_EDGE - Q(".525")
ODD_WIDTH = ODD_EDGE - Q(".519")
ROWS = 96
SHORT_ROWS = 32
SCALE = 10**18


def rounded_cell(value):
    scaled = value * SCALE
    return -(-scaled.numerator // scaled.denominator)


def paired_kernel_upper(cap, loss):
    ratio = loss / cap
    assert 0 <= ratio < 1
    log_upper = ratio + ratio**2 / 2 + ratio**3 / (3 * (1 - ratio))
    return log_upper / (2 * cap - loss)


def even_charge(rho, loss):
    assert rho + LEVEL < 1
    assert 0 < loss <= Q(".0045")
    assert EARLY_STOP - 3 * loss > U_HI + 2 * Q(".050")
    assert EARLY_STOP + loss < THRESHOLD
    assert EARLY_STOP - 3 * loss - U_HI - (LEVEL - U_HI) / 3 > GAP / 2 + loss
    assert GAP / 2 - loss > (GAP / 2 + loss) / 3

    prefactor = (2 / rho - 1) * Q(25, 7) * GAMMA
    du = (U_HI - U_LO) / ROWS
    de = loss / ROWS
    dz = Q(1, SHORT_ROWS)
    total = 0
    for i in range(ROWS):
        u_lo, u_hi = U_LO + i * du, U_LO + (i + 1) * du
        parent_cap = (LEVEL - u_hi) / 3
        parent_loss_ceiling = (u_hi - START) / 3
        for j in range(ROWS):
            e_lo, e_hi = j * de, (j + 1) * de
            width_hi = loss - e_lo
            for slope in (1, -3):
                a_lo, a_hi = sorted((slope * e_lo, slope * e_hi))
                parent_loss = parent_loss_ceiling - a_lo
                if parent_loss <= 0:
                    continue
                parent = paired_kernel_upper(parent_cap, parent_loss)
                cap = GAP / 2 - max(a_hi, a_hi / 3)
                factor = prefactor * abs(slope) * parent * width_hi * du * de * dz / u_lo
                for k in range(SHORT_ROWS):
                    t_hi = width_hi * (k + 1) * dz
                    t_lo = (loss - e_hi) * k * dz
                    kernel = paired_kernel_upper(cap, t_hi)
                    total += rounded_cell(factor * kernel / (GAP / 2 + e_lo + t_lo))
    return Q(total, SCALE)


def odd_charge():
    rho, auxiliary_level = Q(".398"), Q(".600")
    assert rho + auxiliary_level == Q(".998")
    loss = ODD_WIDTH
    assert loss == Q(1, 3000)
    a_min = THRESHOLD - 3 * loss / 2
    x_min = GAP / 3 - loss
    x_max = GAP / 3 + loss / 2
    assert x_min == Q(".020") and x_max == Q(".0205") < Q(".027")
    assert 2 + (auxiliary_level - LEVEL) / x_max > 3

    last_pair_area = 3 * loss**2 / 4
    prefactor = last_pair_area * (2 / rho) * Q(25, 21) * GAMMA / x_min**2
    du = (U_HI - U_LO) / ROWS
    total = 0
    for i in range(ROWS):
        u_lo, u_hi = U_LO + i * du, U_LO + (i + 1) * du
        cap_hi = (LEVEL - u_lo) / 3
        b_min = max(3 * a_min - 2 * LEVEL, (a_min + u_lo) / 2)
        b_max = min(THRESHOLD - 2 * x_min, (2 * LEVEL + u_hi) / 3)
        db = (b_max - b_min) / ROWS
        for j in range(ROWS):
            b_lo, b_hi = b_min + j * db, b_min + (j + 1) * db
            w_lo, w_hi = b_lo - u_hi, b_hi - u_lo
            assert w_lo > 0
            x3_min = max(x_min, (a_min - b_hi) / 2)
            x3_max = min(w_hi / 2, (LEVEL - b_lo) / 3, THRESHOLD - b_lo - x_min)
            if x3_max <= x3_min:
                continue
            dx = (x3_max - x3_min) / SHORT_ROWS
            factor = prefactor * du * db * dx / (u_lo * w_lo)
            for k in range(SHORT_ROWS):
                x_lo, x_hi = x3_min + k * dx, x3_min + (k + 1) * dx
                r = min(2 * cap_hi / w_lo - 1, 1 - 2 * x_lo / w_hi)
                if r <= 0:
                    continue
                assert r < 1
                log_upper = 2 * r + 2 * r**3 / (3 * (1 - r**2))
                x4_lo = max(x_min, a_min - b_hi - x_hi)
                total += rounded_cell(factor * log_upper / (x_lo * x4_lo))
    return Q(total, SCALE)


def exponents_at(edges, regime):
    for u in edges:
        if regime == 4:
            cap = (LEVEL - u) / 3
            loss = (u - START) / 3 + Q(".012")
            word = (cap - loss / 4, cap - 3 * loss / 4, Q(".03445"), Q(".03430"))
        else:
            mean = (Q(".4988") - u) / 4
            word = tuple(mean + Q(offset) for offset in (".004", ".003", "-.003", "-.004"))
            word += (Q(".02028"),)
        assert GAMMA > word[0] and all(a > b for a, b in zip(word, word[1:]))
        running = u
        for index, prime_exponent in enumerate(word, 1):
            if index % 2:
                assert running + 3 * prime_exponent < LEVEL
            running += prime_exponent
            if index < regime:
                assert running < THRESHOLD
        assert running == {4: Q(".52525"), 5: Q(".51908")}[regime]
    print(f"Depth {regime}: affine strict witnesses at both endpoints of the full q band")


def check_finite_signatures():
    q = 101
    prefix = (83, 79, 73, 71, 67)
    tail_primes = (29, 23, 19, 17, 13, 11, 7, 5, 3)
    count = 0
    for r in (4, 5):
        word = prefix[:r]
        k = q * prod(word)
        threshold = (k + q * prod(word[:-1])) // 2
        assert first_crossing(word, q, threshold) == word
        tail_parity = 1 - r % 2
        for level in (5_500, 12_000, 50_000):
            for tail in subsets(tail_primes):
                assert coefficient(word + tail, k * level, q) == (-1)**r * coefficient(
                    tail, level, 1, tail_parity
                )
                count += 1
    print(f"Even and odd complete-tail signs: {count} exact coefficient comparisons")


if __name__ == "__main__":
    verify_euler_bound()
    check_finite_signatures()
    exponents_at((U_LO, U_HI), 4)
    exponents_at((U_LO, U_HI), 5)
    assert Q(".438") + LEVEL == Q(".998")
    assert Q(".021") + LEVEL == Q(".581") < Q(25, 43)
    even = even_charge(Q(".438"), EVEN_WIDTH)
    odd = odd_charge()
    even_bound, odd_bound = Q(".000183"), Q(".000047")
    assert even < even_bound and odd < odd_bound
    total_bound = Q(".001765") + even_bound + odd_bound
    assert total_bound == Q(".001995") < Q(".002")
    print(f"Fourth even crossing above .525: {even} < .000183")
    print(f"Fifth odd crossing above .519: {odd} < .000047")
    print("Combined with the two disjoint old families: < .001995 < .002")
    fibonacci_even = even_charge(Q(".021"), EVEN_EDGE - Q(".5285"))
    assert fibonacci_even < Q(".000044")
    assert Q(".001953") + Q(".000044") == Q(".001997") < Q(".002")
    print(f"Fibonacci fourth even crossing above .5285: {fibonacci_even} < .000044")
    print("Combined with the disjoint old Fibonacci families: < .001997 < .002")
