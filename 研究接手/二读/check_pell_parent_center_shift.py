"""Exact Pell digit-moment replay for the rare-window parent-center shift."""

from collections import defaultdict
from fractions import Fraction as F


def pell_moments(length, lower_sum_index=0, parity=None):
    """Count legal words and the first two raw moments of their selected sum."""
    states = {(False, 0, 0): (1, 0, 0)}
    for i in range(length-1, -1, -1):
        next_states = defaultdict(lambda: [0, 0, 0])
        for (forced, physical, angle), (count, first, second) in states.items():
            allowed = (0,) if forced else range(2 if i == 0 else 3)
            for digit in allowed:
                even_digit = (digit & 1) if i % 2 == 0 else 0
                odd_digit = (digit & 1) if i % 2 else 0
                key = (digit == 2, physical ^ even_digit, angle ^ odd_digit)
                value = digit if i >= lower_sum_index else 0
                out = next_states[key]
                out[0] += count
                out[1] += first+value*count
                out[2] += second+2*value*first+value*value*count
        states = next_states
    retained = [row for (_, p, f), row in states.items()
                if parity is None or parity == (p, f)]
    return tuple(sum(row[i] for row in retained) for i in range(3))


def denominator(length):
    previous, current = 0, 1
    for _ in range(length):
        previous, current = current, 2*current+previous
    return current


def check(length, coarse_depth, lock_increment):
    rare_depth = coarse_depth+lock_increment
    assert length % 2 == coarse_depth % 2 == rare_depth % 2 == 0
    count, ordinary, _ = pell_moments(length, coarse_depth)
    assert count == denominator(length)
    tail_length = length-rare_depth
    host_count, host_total, _ = pell_moments(tail_length)
    parity_count, parity_total, _ = pell_moments(tail_length, parity=(1,1))
    assert host_count == denominator(tail_length)
    assert F(1,5) < F(parity_count,host_count) < F(3,10)
    host_mean = F(host_total,host_count)
    conditional_mean = F(parity_total,parity_count)
    shift = rare_depth+conditional_mean-coarse_depth-F(ordinary,count)

    sqrt2_over_4_lower = F(353553390593,10**12)
    sqrt2_over_4_upper = F(353553390594,10**12)
    assert sqrt2_over_4_lower**2 < F(1,8) < sqrt2_over_4_upper**2
    assert abs(host_mean-conditional_mean) < 5
    assert (sqrt2_over_4_lower*lock_increment-5
            < shift < sqrt2_over_4_upper*lock_increment+5)
    print("K, frozen prefix, additional lock, shift/lock, parity fraction:",
          length,coarse_depth,lock_increment,float(shift/lock_increment),
          float(F(parity_count,host_count)))


if __name__ == "__main__":
    for K, depth, added in ((256,8,16),(1024,16,32),(4096,32,64)):
        check(K,depth,added)
