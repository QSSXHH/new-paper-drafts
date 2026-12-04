"""Exact finite-difference and carry-state checks for the two-track proof."""

from dataclasses import dataclass
from itertools import product
from math import comb
from random import Random


@dataclass(frozen=True)
class Pair:
    modulus: int
    first: int
    second: int
    rudin_on_second_track: bool

    def exponent(self, n, shift, width, previous):
        other = (n + shift) % width
        sign = (n & (n >> 1)).bit_count() + previous[0] * (n & 1)
        if self.rudin_on_second_track:
            sign += (other & (other >> 1)).bit_count() + previous[1] * (other & 1)
        exponent = (
            (self.modulus // 2) * sign
            + self.first * n.bit_count()
            + self.second * other.bit_count()
        )
        return exponent % self.modulus


def output_state(n, shift, width):
    other = n + shift
    return (n >= width // 2, other // width, other % width >= width // 2)


def largest_output_cell(shift, width):
    cuts = sorted({0, width, width // 2, width - shift, (width // 2 - shift) % width})
    return max(zip(cuts, cuts[1:]), key=lambda pair: pair[1] - pair[0])


def find_witness(pair, order, shift, width, previous):
    left, right = largest_output_cell(shift, width)
    assert output_state(left, shift, width) == output_state(right - 1, shift, width)
    assert (right // (width // 64)) - ((left + width // 64 - 1) // (width // 64)) >= 9
    weights = [(-1) ** j * comb(order, j) for j in range(order + 1)]
    for start in range(left, right - order):
        change = sum(
            weight * pair.exponent(start + j, shift, width, previous)
            for j, weight in enumerate(weights)
        )
        if change % pair.modulus:
            return start
    raise AssertionError((pair, order, shift, width, previous))


def read_word(values, shift, bits, state, pair):
    """Independent bit-level simulation, including boundary carries."""
    first_carry, second_carry, first_memory, second_memory = state
    exponent = 0
    for i in range(bits):
        column = sum((word >> i) & 1 for word in values)
        first_bit = (first_carry + column) & 1
        second_bit = (second_carry + column + ((shift >> i) & 1)) & 1
        sign = first_memory * first_bit
        if pair.rudin_on_second_track:
            sign += second_memory * second_bit
        exponent += (
            (pair.modulus // 2) * sign + pair.first * first_bit
            + pair.second * second_bit
        )
        first_carry = (first_carry + column) >> 1
        second_carry = (second_carry + column + ((shift >> i) & 1)) >> 1
        first_memory, second_memory = first_bit, second_bit
    return (first_carry, second_carry, first_memory, second_memory), exponent % pair.modulus


def replay_reset_and_witness(pair, order, main_shift, width, rng):
    prefix = (16 * (order + 3) - 1).bit_length()
    words = (0,) * order
    initial_states = [
        (rng.randrange(order + 2), rng.randrange(order + 3),
         rng.randrange(2), rng.randrange(2))
        for _ in product(range(2), repeat=order)
    ]
    shift_prefix = rng.randrange(1 << prefix)
    for base in range(2 * (order + 2) + 1):
        reset = [read_word((base, *words), shift_prefix, prefix, state, pair)[0]
                 for state in initial_states]
        if len(set(reset)) == 1:
            break
    else:
        raise AssertionError((pair, order, initial_states, shift_prefix))
    first_carry, other_carry, first_memory, other_memory = reset[0]
    assert (first_carry, first_memory) == (0, 0)
    target = main_shift + other_carry
    start = find_witness(pair, order, target, width, (first_memory, other_memory))

    block = width.bit_length() - 1
    full_shift = shift_prefix + (main_shift << prefix)
    left_word = base + (start << prefix)
    terminals = []
    difference = 0
    for state, vertex in zip(initial_states, product(range(2), repeat=order)):
        active = tuple(bit << prefix for bit in vertex)
        signed = (-1) ** sum(vertex)
        finish, nontrivial = read_word(
            (left_word, *active), full_shift, block + prefix, state, pair
        )
        finish_flat, flat = read_word(
            (left_word, *words), full_shift, block + prefix, state, pair
        )
        assert finish == finish_flat
        terminals.append(finish)
        difference += signed * (nontrivial - flat)
    assert len(set(terminals)) == 1
    assert difference % pair.modulus


def verify_local_witnesses():
    rng = Random(133)
    cases = (
        (Pair(2, 0, 1, False), 2, 16),
        (Pair(2, 0, 0, True), 2, 16),
        (Pair(2, 0, 1, True), 2, 16),
        (Pair(4, 1, 3, False), 3, 64),
        (Pair(4, 1, 1, True), 4, 64),
        (Pair(6, 1, 1, True), 3, 128),  # purely odd residual character
        (Pair(6, 1, 5, True), 4, 128),
        (Pair(12, 4, 1, False), 5, 128),
        (Pair(10, 1, 2, True), 6, 256),
    )
    checked = combined = 0
    for pair, order, period in cases:
        width = 64 * period
        resonant = pair.rudin_on_second_track and (pair.first + pair.second) % pair.modulus == 0
        targets = range(width + 1) if order == 2 else (
            *range(period + 1),
            *(width // 2 + h for h in range(period + 1)),
            *(rng.randrange(width + 1) for _ in range(48)),
            width,
        )
        for shift in targets:
            if not resonant or shift % period not in (0, period // 2):
                for previous in ((0, 0), (1, 0), (0, 1), (1, 1)):
                    find_witness(pair, order, shift, width, previous)
                    checked += 1

        for _ in range(32):
            target = rng.randrange(width)
            # The low k-1 word is nonconstant before and after adding the carry.
            if resonant:
                target = (target // period) * period + 1
            replay_reset_and_witness(pair, order, target, width, rng)
            combined += 1
    return checked, combined


def verify_complement():
    checked = 0
    for bits in range(1, 16):
        width = 1 << bits
        for n in range(width):
            complement = width - 1 - n
            assert n.bit_count() + complement.bit_count() == bits
            total = (n & (n >> 1)).bit_count()
            total += (complement & (complement >> 1)).bit_count()
            assert (total - bits + 1 - (n & 1) - (n >> (bits - 1))) % 2 == 0
            checked += 1
    return checked


if __name__ == "__main__":
    local, combined = verify_local_witnesses()
    print("Exact local unit-difference witnesses:", local)
    print("Exact two-track prefix and main-block comparisons:", combined)
    print("Exact reflected-word identities:", verify_complement())
