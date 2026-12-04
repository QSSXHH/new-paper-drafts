"""Exact finite checks for the v119 return test and target examples."""

from collections import deque
from fractions import Fraction
from itertools import product
from random import Random


def leading_value(word, base=3):
    return sum(digit * base**index for index, digit in enumerate(word))


def shortest_word(graph, start, finish):
    queue = deque([(start, ())])
    reached = {start}
    while queue:
        state, word = queue.popleft()
        if state == finish:
            return word
        for digit, target in graph[state]:
            if target not in reached:
                reached.add(target)
                queue.append((target, word + (digit,)))
    raise ValueError("graph must be strongly connected")


def normalized_return(word):
    return Fraction(leading_value(word), 1 - 3 ** len(word))


def run_word(graph, start, word):
    state = start
    for digit in word:
        state = dict(graph[state])[digit]
    return state


def check_graph(graph):
    short_returns = []
    for state, outgoing in enumerate(graph):
        short_returns.append(
            min(
                ((digit,) + shortest_word(graph, target, state) for digit, target in outgoing),
                key=len,
            )
        )
    potentials = [normalized_return(word) for word in short_returns]

    witness_found = False
    for state, outgoing in enumerate(graph):
        for digit, target in outgoing:
            if digit == potentials[state] - 3 * potentials[target]:
                continue
            witness_found = True
            back = shortest_word(graph, target, state)
            candidates = ((state, (digit,) + back), (target, back + (digit,)))
            for vertex, loop in candidates:
                if normalized_return(loop) == potentials[vertex]:
                    continue
                short = short_returns[vertex]
                left, right = short + loop, loop + short
                assert len(left) == len(right) <= 2 * len(graph)
                assert run_word(graph, vertex, left) == run_word(graph, vertex, right) == vertex
                assert leading_value(left) != leading_value(right)
                break
            else:
                raise AssertionError("failed edge must produce a short return witness")

    # Independently enumerate the projected values of short closed paths.
    direct = False
    for start in range(len(graph)):
        paths = [(start, 0)]
        for length in range(1, 2 * len(graph) + 1):
            position_weight = 3 ** (length - 1)
            paths = [
                (target, value + digit * position_weight)
                for state, value in paths
                for digit, target in graph[state]
            ]
            direct |= len({value for end, value in paths if end == start}) > 1
    assert direct == witness_found
    return direct


def check_short_witnesses():
    passive = (((3, 1), (0, 2)), ((0, 0),), ((1, 0),))
    active = passive[:2] + (((2, 0),),)
    assert not check_graph(passive)
    assert check_graph(active)

    rng = Random(119)
    trial_count = 150
    for _ in range(trial_count):
        size = rng.randint(1, 4)
        rows = []
        for state in range(size):
            digit = rng.randrange(4)
            row = [(digit, (state + 1) % size)]
            if rng.randrange(2):
                row.append(((digit + 1) % 4, rng.randrange(size)))
            rows.append(tuple(row))
        check_graph(tuple(rows))
    return trial_count + 2


def word_values(weights, offset, blocks, count):
    return {
        sum(
            digit * weights[offset + 2 * position + inner]
            for position, block in enumerate(choices)
            for inner, digit in enumerate(block)
        )
        for choices in product(blocks, repeat=count)
    }


def check_phase_and_repeated_root():
    phase = [2 * ((4 + (-1) ** i) * 3**i + 2**i) for i in range(20)]
    repeated = [2 * (i + 1) * 3**i for i in range(20)]
    for i in range(len(phase) - 1):
        difference = 9 * phase[i] - 5 * phase[i + 1]
        assert difference == -2 ** (i + 1) - (96 * 3**i if i % 2 else 0)
        assert 3 * repeated[i] - repeated[i + 1] == -2 * 3 ** (i + 1)
    for count in range(1, 9):
        even = word_values(phase, 0, ((9, 0), (0, 5)), count)
        odd = word_values(phase, 1, ((9, 0), (0, 5)), count)
        assert len(even) == len(odd) == 2**count
        assert max(even) - min(even) == 2 * sum(4**j for j in range(count))
        assert len(word_values(repeated, 0, ((3, 0), (0, 1)), count)) == 2**count


def check_oscillatory_roots():
    real, imag = 1, 0
    weights, real_factors = [], []
    for i in range(30):
        weights.append(2 * (6 * 10**i + 2 ** (i + 1) * real))
        assert real % 2 == 1 and imag % 4 == 0
        real_factors.append(real + 2 * imag)
        real, imag = 3 * real - 4 * imag, 4 * real + 3 * imag

    for i in range(len(weights) - 1):
        difference = 10 * weights[i] - weights[i + 1]
        assert difference == 2 ** (i + 4) * real_factors[i]
        assert real_factors[i] % 2 == 1
    for i in range(len(weights) - 2):
        assert max(25 * abs(real_factors[i]), abs(real_factors[i + 2])) > 25 * 5**i
    for count in range(1, 9):
        values = word_values(weights, 0, ((10, 0), (0, 1)), count)
        assert len(values) == 2**count


def check_tied_growth():
    weights = [3**i + 2**i for i in range(20)]
    for count in range(1, 9):
        top = weights[2 * count + 1]
        passive = {
            weights[0] + 9 * top + value
            for value in word_values(weights, 1, ((3, 0), (0, 1)), count)
        }
        assert len(passive) == 2**count
        assert max(passive) - min(passive) == 2 * sum(4**j for j in range(count))
        for branching in (2, 3):
            blocks = tuple((digit, 0) for digit in range(branching))
            active = {4 * top + value for value in word_values(weights, 1, blocks, count)}
            assert len(active) == branching**count and max(active) < min(passive)


if __name__ == "__main__":
    print(f"Potential equations and bounded return witnesses: {check_short_witnesses()} graphs")
    check_phase_and_repeated_root()
    print("Phase cancellation and repeated-root examples: passed")
    check_oscillatory_roots()
    print("Oscillatory roots, exact valuations, and two-offset lower bounds: passed")
    check_tied_growth()
    print("Tied and lower branching growth examples: passed")
