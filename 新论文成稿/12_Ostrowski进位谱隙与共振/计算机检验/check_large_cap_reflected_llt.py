"""Exact checks of the complete reflected path model and its two variances."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt


F, G, C = range(3)


def continuants(caps):
    result = [1]
    previous = 0
    for cap in caps:
        previous, current = result[-1], cap*result[-1] + previous
        result.append(current)
    return result


def greedy_word(n, denominators):
    word = [0] * (len(denominators) - 1)
    for i in reversed(range(len(word))):
        word[i], n = divmod(n, denominators[i])
    assert n == 0
    return word


def edges(cap, state):
    """Next state, digit sum, and interval of possible first digits."""
    if state == F:
        return ((G, cap - 1, range(cap)), (C, cap, range(cap + 1)))
    if state == G:
        return ((G, cap, range(1, cap)), (C, cap + 1, range(1, cap + 1)))
    return ((F, 0, range(1)),)


def path_choices(caps, q, depth, state, x, y, z1, z2, loss):
    if depth == 0:
        if state != C:
            yield x, y, z1, z2, loss, state
        return
    position = depth - 1
    cap, scale = caps[position], q[position]
    for next_state, digit_sum, left_digits in edges(cap, state):
        for left in left_digits:
            right = digit_sum - left
            yield from path_choices(
                caps, q, position, next_state, x + left*scale, y + right*scale,
                z1 + left, z2 + right, loss + (cap if state == C else 0),
            )


def verify_word(caps):
    q = continuants(caps)
    target = q[-1] - 1
    hist = Counter()
    seen = set()
    for x, y, z1, z2, loss, terminal in path_choices(caps, q, len(caps), F, 0, 0, 0, 0, 0):
        assert 0 <= x <= target and x + y == target
        assert x not in seen
        seen.add(x)
        assert (z1, z2) == (sum(greedy_word(x, q)), sum(greedy_word(y, q)))
        assert z1 + z2 == sum(caps) - loss - (terminal == G)
        hist[z1, z2] += 1
    assert len(seen) == q[-1]
    return hist


def exact_moments(cap, depth):
    # At each state: mass, sum of T, sum of T^2, and 3*sum of (Z-Z')^2.
    states = [(1, 0, 0, 0), (0, 0, 0, 0), (0, 0, 0, 0)]
    for _ in range(depth):
        output = [[0, 0, 0, 0] for _ in range(3)]
        for state, (mass, first, second, diff3) in enumerate(states):
            skip = int(state == C)
            for next_state, _, left_digits in edges(cap, state):
                width = len(left_digits)
                data = output[next_state]
                data[0] += width*mass
                data[1] += width*(first + skip*mass)
                data[2] += width*(second + 2*skip*first + skip*mass)
                data[3] += width*(diff3 + mass*(width*width - 1))
        states = output

    mass = states[F][0] + states[G][0]
    sum_first, sum_second, diff3 = 0, 0, 0
    for terminal in (F, G):
        count, first, second, third = states[terminal]
        top = cap*depth - (terminal == G)
        sum_first += top*count - cap*first
        sum_second += top*top*count - 2*top*cap*first + cap*cap*second
        diff3 += third
    variance_sum = Fraction(sum_second, mass) - Fraction(sum_first, mass)**2
    variance_difference = Fraction(diff3, 3*mass)
    return Fraction(states[F][0], mass), variance_sum, variance_difference


def floor_label(n, cap):
    shifted = n + 1
    return (isqrt(shifted*shifted*(cap*cap + 4)) - cap*shifted)//2


def verify_locked_sheets(cap, depth):
    q = continuants([cap]*depth)
    target = q[-1] - 1
    p = [0, 1]
    for _ in range(1, depth - 1):
        p.append(cap*p[-1] + p[-2])
    words = [greedy_word(n, q) for n in range(q[-1])]
    checked = 0
    for n, left in enumerate(words):
        right = words[target - n]
        for j in range(1, depth):
            low = sum(q[i]*(left[i] + right[i]) for i in range(j))
            state = {q[j] - 1: F, q[j] + q[j - 1] - 1: G, q[j - 1] - 1: C}[low]
            for parity in (0, 1):
                expected = -int((depth - 1) % 2 == parity)
                if state == F and (j - 1) % 2 == parity:
                    expected += 1
                if state == C and j % 2 == parity:
                    expected += 1
                actual = sum(left[i] + right[i] for i in range(j, depth) if i % 2 == parity)
                assert (actual - expected) % cap == 0
            for sample, word in ((n, left), (target - n, right)):
                even = sum(word[i] for i in range(j, depth) if i % 2 == 0)
                odd = sum(word[i] for i in range(j, depth) if i % 2 == 1)
                assert (sample - sum(q[i]*word[i] for i in range(j)) - even) % cap == 0
                assert (floor_label(sample, cap) - sum(p[i]*word[i] for i in range(j))
                        - odd) % cap == 0
            checked += 1
    return checked


def main():
    checked = 0
    for depth in range(1, 7):
        for caps in product((1, 2, 3), repeat=depth):
            verify_word(caps)
            checked += 1
    print(f"Exact path/greedy agreement and weighted skip identity on {checked} cap words.")
    for cap in (2, 3, 4, 5):
        hist = verify_word([cap]*5)
        mass = sum(hist.values())
        first = Fraction(sum((a + b)*count for (a, b), count in hist.items()), mass)
        second = Fraction(sum((a + b)**2*count for (a, b), count in hist.items()), mass)
        diff = Fraction(sum((a - b)**2*count for (a, b), count in hist.items()), mass)
        rare = Fraction(sum(count for (a, b), count in hist.items() if (a + b) % cap == 0), mass)
        assert exact_moments(cap, 5) == (rare, second - first*first, diff)
        assert {(a + b) % cap for a, b in hist} <= {0, cap - 1}
    print("Exact agreement of the terminal and second-moment recursion with four full histograms.")
    sheets = sum(verify_locked_sheets(cap, 5) for cap in (2, 3, 4, 5))
    print(f"Exact locked-word state and physical/floor parity identities on {sheets} cases.")
    print("h, D, h*Pr(S=0 mod h), Var(S)/(hD), Var(Z-Z')/(h^2D)")
    for cap in (8, 16, 32, 64, 128):
        depth = cap*cap
        rare, variance_sum, variance_difference = exact_moments(cap, depth)
        scales = cap*rare, variance_sum/(cap*depth), variance_difference/(cap*cap*depth)
        assert Fraction(1, 2) < scales[0] < Fraction(3, 2)
        assert Fraction(1, 2) < scales[1] < Fraction(3, 2)
        assert Fraction(1, 5) < scales[2] < Fraction(1, 2)
        print(cap, depth, *(f"{float(value):.9f}" for value in scales))


if __name__ == "__main__":
    main()
