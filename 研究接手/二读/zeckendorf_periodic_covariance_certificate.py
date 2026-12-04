"""Exact fixed-target Zeckendorf covariance certificate. Standard library only."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import product


def sign(value):
    return (value > 0) - (value < 0)


def phi_sign(constant, linear):
    """Sign of constant + linear * (1+sqrt(5))/2, by integer comparisons."""
    rational = 2 * constant + linear
    if rational == 0:
        return sign(linear)
    if linear == 0 or sign(rational) == sign(linear):
        return sign(rational)
    return sign(rational) * sign(rational**2 - 5 * linear**2)


def admissible(state):
    r, s, previous_x, previous_y = state
    previous = previous_x + previous_y
    return all(
        phi_sign(*coefficients) > 0
        for coefficients in (
            (r + 1, 1 - s),  # r - phi*s > -phi**2
            (-1 - r, 2 + s),  # r - phi*s < 2*phi - 1
            (s - r, 1 - s),  # r + s/phi < phi
            (r - s + previous, s + 2 - previous),
        )
    )


STATES = frozenset(
    state
    for state in product(range(-5, 6), range(-2, 3), (0, 1), (0, 1))
    if admissible(state)
)
START = (0, 0, 0, 0)


def step(state, target):
    r, s, previous_x, previous_y = state
    for x, y in product(range(2 - previous_x), range(2 - previous_y)):
        delta = x + y - target
        end = (r + s + delta, r + delta, x, y)
        if end in STATES:
            yield end, x, y


def paths(word, start):
    """Return counts keyed by (last state, first digit sum, second digit sum)."""
    counts = Counter({(start, 0, 0): 1})
    for target in map(int, word):
        next_counts = Counter()
        for (state, x, y), count in counts.items():
            for end, a, b in step(state, target):
                next_counts[end, x + a, y + b] += count
        counts = next_counts
    return counts


def reach(initial, graph):
    reached = set(initial)
    pending = list(reached)
    while pending:
        unseen = graph[pending.pop()] - reached
        reached.update(unseen)
        pending.extend(unseen)
    return reached


def period_graph(period):
    edges = {state: paths(period, state) for state in STATES}
    forward = {state: {end for end, _, _ in row} for state, row in edges.items()}
    backward = {state: set() for state in STATES}
    for state, endpoints in forward.items():
        for end in endpoints:
            backward[end].add(state)
    live = reach([START], forward) & reach(
        [state for state in STATES if state[0] == 0], backward
    )
    assert all(live <= reach([state], forward) for state in live)
    assert (START, 1, 0) in edges[START] and (START, 0, 1) in edges[START]
    return sorted(live), edges


def add(*polynomials):
    result = defaultdict(int)
    for polynomial in polynomials:
        for powers, coefficient in polynomial.items():
            result[powers] += coefficient
    return {powers: value for powers, value in result.items() if value}


def multiply(left, right):
    result = defaultdict(int)
    for (a, b), left_coefficient in left.items():
        for (c, d), right_coefficient in right.items():
            result[a + c, b + d] += left_coefficient * right_coefficient
    return {powers: value for powers, value in result.items() if value}


def monomial(power_lambda=0, power_x=0, coefficient=1):
    return {(power_lambda, power_x): coefficient}


def difference_characteristic(live, edges):
    """Determinant of lambda I - M(x,x**-1) as an exact Laurent polynomial."""
    size = len(live)
    entries = []
    for i, state in enumerate(live):
        row = []
        for j, end in enumerate(live):
            terms = [
                monomial(power_x=x - y, coefficient=-count)
                for (destination, x, y), count in edges[state].items()
                if end == destination
            ]
            if i == j:
                terms.append(monomial(power_lambda=1))
            row.append(add(*terms))
        entries.append(row)

    @lru_cache(None)
    def remaining(columns):
        if not columns:
            return monomial()
        row = size - len(columns)
        return add(
            *(
                multiply(
                    entries[row][column],
                    multiply(
                        monomial(coefficient=(-1) ** position),
                        remaining(columns[:position] + columns[position + 1 :]),
                    ),
                )
                for position, column in enumerate(columns)
                if entries[row][column]
            )
        )

    return remaining(tuple(range(size)))


def expected_characteristic(period):
    u = add(monomial(power_x=1), monomial(power_x=-1))
    u2 = multiply(u, u)
    if period == "10":
        return add(
            monomial(power_lambda=3),
            multiply(monomial(power_lambda=2, coefficient=-2), u),
            multiply(monomial(power_lambda=1), u2),
            monomial(coefficient=-1),
        )
    assert period == "100"
    two_plus_u = add(monomial(coefficient=2), u)
    return add(
        monomial(power_lambda=4),
        multiply(monomial(power_lambda=3, coefficient=-1), two_plus_u),
        monomial(power_lambda=2, coefficient=-2),
        multiply(monomial(power_lambda=1), two_plus_u),
        multiply(u, u2),
        multiply(monomial(coefficient=-1), u2),
        multiply(monomial(coefficient=-2), u),
        monomial(),
    )


def q_add(left, right):
    return left[0] + right[0], left[1] + right[1]


def q_multiply(left, right):
    a, b = left
    c, d = right
    return a * c + 5 * b * d, a * d + b * c


def q_scale(value, factor):
    return value[0] * factor, value[1] * factor


def q_divide(numerator, denominator):
    a, b = denominator
    return q_multiply(numerator, (a / (a * a - 5 * b * b), -b / (a * a - 5 * b * b)))


def derivative_at_root(polynomial, root, lambda_order, t_order):
    powers = [(Fraction(1), Fraction(0))]
    for _ in range(max(power for power, _ in polynomial)):
        powers.append(q_multiply(powers[-1], root))
    result = (Fraction(0), Fraction(0))
    for (power, frequency), coefficient in polynomial.items():
        if lambda_order and power == 0:
            continue
        factor = coefficient * (power if lambda_order else 1) * frequency**t_order
        result = q_add(result, q_scale(powers[power - lambda_order], factor))
    return result


def covariance(period):
    live, edges = period_graph(period)
    determinant = difference_characteristic(live, edges)
    expected = expected_characteristic(period)
    zero_multiplicity = len(live) - max(power for power, _ in expected)
    assert determinant == multiply(monomial(power_lambda=zero_multiplicity), expected)
    roots = {"10": (Fraction(3, 2), Fraction(1, 2)), "100": (Fraction(2), Fraction(1))}
    root = roots[period]
    assert derivative_at_root(expected, root, 0, 0) == (0, 0)
    assert derivative_at_root(expected, root, 0, 1) == (0, 0)
    derivative_lambda = derivative_at_root(expected, root, 1, 0)
    derivative_tt = derivative_at_root(expected, root, 0, 2)
    difference_variance = q_divide(
        q_scale(derivative_tt, -1), q_scale(q_multiply(root, derivative_lambda), len(period))
    )
    marginal = (Fraction(0), Fraction(1, 25))
    off_diagonal = q_add(marginal, q_scale(difference_variance, Fraction(-1, 2)))
    return len(live), difference_variance, off_diagonal


def fibonacci_weights(length):
    values = [1, 2]
    while len(values) < length:
        values.append(values[-1] + values[-2])
    return values[:length]


def word_value(word, weights):
    return sum(int(bit) * value for bit, value in zip(reversed(word), weights))


def greedy_sum(number, weights):
    value = 0
    for weight in reversed(weights):
        if weight <= number:
            number -= weight
            value += 1
    assert number == 0
    return value


def check_word(word):
    weights = fibonacci_weights(len(word))
    target = word_value(word, weights)
    exhaustive = Counter(
        (greedy_sum(n, weights), greedy_sum(target - n, weights))
        for n in range(target + 1)
    )
    automaton = Counter()
    for (state, x, y), count in paths(word, START).items():
        if state[0] == 0:
            automaton[x, y] += count
    assert automaton == exhaustive, word


def display(pair):
    return f"{pair[0]} + ({pair[1]}) sqrt(5)"


def main():
    checked = 0
    for digits in product("01", repeat=8):
        word = "".join(digits)
        if "11" not in word:
            check_word(word)
            checked += 1
    print(f"Exact pair histograms checked for all {checked} legal 8-position targets.")
    results = {
        "10": (Fraction(1, 2), Fraction(-13, 50)),
        "100": (Fraction(-1), Fraction(137, 300)),
    }
    for period in results:
        for repetitions in range(1, 6):
            check_word(period * repetitions)
        live, difference_variance, off_diagonal = covariance(period)
        assert off_diagonal == results[period]
        print(f"{period}: {live} live states, difference variance/digit = {display(difference_variance)}")
        print(f"{period}: covariance/digit = {display(off_diagonal)}")


if __name__ == "__main__":
    main()
