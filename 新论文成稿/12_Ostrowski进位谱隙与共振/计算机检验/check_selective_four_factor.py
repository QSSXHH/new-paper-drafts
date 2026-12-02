"""Verify the adaptive tail, five-factor threshold and weight obstruction."""

from fractions import Fraction
from math import comb, factorial


COORDINATE_SCALE = 200
MASS_SCALE = 10**12
WEIGHT_SCALE = 10**8
FIVE_FACTOR_MULTIPLIER = Fraction(81, 20)


def ceil_fraction(value):
    return -(-value.numerator // value.denominator)


def log_bounds(x, terms):
    """Bound log((1+x)/(1-x)) for 0 < x < 1."""
    lower = 2 * sum(x ** (2*j + 1) / (2*j + 1) for j in range(terms))
    next_power = 2*terms + 1
    return lower, lower + 2*x**next_power / (next_power * (1 - x*x))


def uniform_grid(first, limit, max_dimension, *, lower):
    """Yield the integer arrays in the reciprocal-prime grid recurrence."""
    if lower:
        weights = [WEIGHT_SCALE // (i+1) for i in range(limit + 1)]
    else:
        weights = [0] + [
            (WEIGHT_SCALE + i - 1) // i for i in range(1, limit + 1)
        ]
    counts = [1]
    for dimension in range(1, max_dimension + 1):
        cap = limit - dimension if lower else limit
        updated = [0]*(cap + 1)
        last_prefix = min(len(counts)-1, cap-first)
        for prefix in range((dimension-1)*first, last_prefix + 1):
            count = counts[prefix]
            for index in range(first, cap-prefix + 1):
                updated[prefix + index] += count*weights[index]
        counts = updated
        yield dimension, counts


def normalized(counts, dimension):
    return Fraction(sum(counts), factorial(dimension)*WEIGHT_SCALE**dimension)


def rounded_box_weights(max_index):
    reciprocal, logarithm = [], []
    for i in range(max_index + 1):
        x = Fraction(2, 11 + 2*i)
        reciprocal.append(ceil_fraction(WEIGHT_SCALE*x))
        logarithm.append(ceil_fraction(WEIGHT_SCALE*(x - x*x/2 + x**3/3)))
    return reciprocal, logarithm


def clipped_cube_volumes(dimension):
    """Return numerators for sum of cube coordinates at most h/2."""
    volumes = [
        sum((-1)**j * comb(dimension, j) * (h - 2*j)**dimension
            for j in range(h//2 + 1))
        for h in range(2*dimension)
    ]
    return volumes, factorial(dimension)*2**dimension


def balanced_subset_lower(bits_by_size):
    lower = 0
    for size in range(1, len(bits_by_size)):
        center = COORDINATE_SCALE//2 - size
        bits = bits_by_size[size]
        below = bits & ((1 << (center+1))-1)
        if below:
            lower = max(lower, below.bit_length()-1)
        above = bits >> (center+1)
        if above:
            excess = (above & -above).bit_length()
            lower = max(lower, center-excess)
    return lower


def adaptive_box_sum(k):
    """Return the scaled upper certificate for the k-factor switched mass."""
    dimension = k - 1
    budget = COORDINATE_SCALE - 11*k
    reciprocal, logarithm = rounded_box_weights(budget//2)
    volumes, volume_denominator = clipped_cube_volumes(dimension)
    denominator = WEIGHT_SCALE**dimension * volume_denominator * 33
    numerator_scale = MASS_SCALE * 200 * COORDINATE_SCALE
    total = 0
    boxes = 0

    def visit(depth, first, used, reciprocal_product, log_product, repetitions,
              previous_run, bits_by_size):
        nonlocal total, boxes
        if depth == dimension:
            remaining = budget - used
            if remaining == 0:
                return
            mass = log_product*volume_denominator
            if remaining < len(volumes):
                mass = min(mass, reciprocal_product*volumes[remaining])
            largest_upper = max(13 + 2*first, COORDINATE_SCALE-11*dimension-used)
            balance = max(11*dimension, min(80, COORDINATE_SCALE-largest_upper),
                          balanced_subset_lower(bits_by_size))
            box_denominator = denominator * repetitions * balance
            total += (mass*numerator_scale + box_denominator-1)//box_denominator
            boxes += 1
            return

        last = (budget-used)//(2*(dimension-depth))
        for index in range(first, last+1):
            value = 11 + 2*index
            subsets = list(bits_by_size) + [0]
            for size in range(depth+1, 0, -1):
                subsets[size] |= subsets[size-1] << value
            run = previous_run + 1 if index == first else 1
            visit(depth+1, index, used+2*index,
                  reciprocal_product*reciprocal[index], log_product*logarithm[index],
                  repetitions*run, run, subsets)

    visit(0, 0, 0, 1, 1, 1, 0, [1])
    return total, boxes


def check_selective_bounds():
    adaptive_total = 0
    for k in (6, 7, 8):
        subtotal, boxes = adaptive_box_sum(k)
        adaptive_total += subtotal
        print(f"k = {k}: {boxes} boxes, upper switched mass at scale 10^12 = {subtotal}")
    masses = [
        (dimension, normalized(counts, dimension))
        for dimension, counts in uniform_grid(110, 1890, 17, lower=False)
    ]
    five_mass = masses[3][1]
    large_tail = Fraction(500, 33)*sum(value for r, value in masses if r >= 8)
    high_mass = Fraction(adaptive_total, MASS_SCALE) + large_tail
    assert five_mass < Fraction(801, 1000)
    assert high_mass < Fraction(301, 100)

    # Largest factor > 2/3. Its denominator is retained because it is singled out.
    grid = 2400
    _, counts = list(uniform_grid(132, 800, 4, lower=False))[-1]
    giant_excess = Fraction()
    for index in range(4*132, len(counts)):
        upper_density = Fraction(grid, grid-index-4)
        excess = Fraction(200*grid, 33*index) - FIVE_FACTOR_MULTIPLIER
        giant_excess += counts[index] * upper_density * excess
    giant_excess /= factorial(4)*WEIGHT_SCALE**4
    assert giant_excess < Fraction(216, 1000)

    # (A/a)-1=35/22 at A=57/400, a=11/200.
    lower, _ = log_bounds(Fraction(13, 57), 4)
    lower *= Fraction(800, 57)
    assert lower > Fraction(651, 100)
    sufficient_loss = (
        Fraction(301, 100) + FIVE_FACTOR_MULTIPLIER*Fraction(801, 1000)
        + Fraction(216, 1000)
    )
    assert sufficient_loss < Fraction(6471, 1000)
    print(f"total k >= 6 upper at scale 10^9 = {ceil_fraction(10**9*high_mass)}")
    print(f"five-factor model upper at scale 10^9 = {ceil_fraction(10**9*five_mass)}")
    print(f"largest-factor > 2/3 excess upper at scale 10^9 = {ceil_fraction(10**9*giant_excess)}")
    print("base coefficient > 6.51; conditional total deduction < 6.471")


def check_weight_obstruction():
    marginal = sum(normalized(counts, r)
                   for r, counts in uniform_grid(29, 471, 16, lower=False) if r >= 3)
    bad_mass = sum(normalized(counts, r)
                  for r, counts in uniform_grid(22, 378, 8, lower=True) if r >= 4)
    assert marginal < 3
    assert bad_mass > Fraction(483, 500)
    a, original_level = Fraction(11, 200), Fraction(1, 7)
    assert 21*(original_level-a) < 2*(1-a)
    _, original_log_upper = log_bounds(Fraction(23, 100), 4)
    assert 14*original_log_upper < Fraction(33, 5)
    assert 7*Fraction(483, 500) > Fraction(33, 5)
    print(f"bad marginal model upper at scale 10^9 = {ceil_fraction(10**9*marginal)}")
    print(f"bad model lower at scale 10^9 = {bad_mass*10**9 // 1}")
    print("all nonnegative one-prime penalties: bracket < 6.6 - 7*0.966 < 0")


if __name__ == "__main__":
    check_selective_bounds()
    check_weight_obstruction()
    print("PASS")
