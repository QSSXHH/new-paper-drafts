"""Independently match endpoint skip transfers to greedy reflected words."""

from collections import Counter
from pathlib import Path
from runpy import run_path


def transfer_row(cap, length, begin, end):
    """Weight each skip inside [begin, end) by 2."""
    f, g, c = 1, 0, 0
    for i in range(length):
        v = 2 if begin <= i < end else 1
        f, g, c = v * c, cap * f + (cap - 1) * g, (cap + 1) * f + cap * g
    return f, g, c


def skip_positions(left, right, cap):
    state = 0
    out = []
    for i, total in enumerate(x + y for x, y in zip(reversed(left), reversed(right))):
        if state == 2:
            assert total == 0
            out.append(i)
            state = 0
        elif total == cap - (state == 0):
            state = 1
        else:
            assert total == cap + (state == 1)
            state = 2
    assert state != 2
    return out


def main():
    src = run_path(str(Path(__file__).with_name("check_large_cap_reflected_llt.py")))
    continuants, greedy_word = src["continuants"], src["greedy_word"]
    checks = 0
    for cap in (2, 3, 4, 5, 7):
        for depth in range(3, 6):
            q = continuants([cap] * depth)
            words = [tuple(greedy_word(n, q)) for n in range(q[-1])]
            skips = [skip_positions(x, y, cap) for x, y in zip(words, reversed(words))]
            for lock in range(1, depth - 1):
                length = depth - lock
                terminal_states = {q[lock] - 1: 0, q[lock] + q[lock - 1] - 1: 1,
                                   q[lock - 1] - 1: 2}
                for size in range(1, length + 1):
                    for begin in {0, length - size}:
                        end = begin + size
                        direct = Counter()
                        for x, y, z in zip(words, reversed(words), skips):
                            count = 2 ** sum(begin <= i < end for i in z)
                            direct[x[:lock], y[:lock]] += count
                        model = transfer_row(cap, length, begin, end)
                        for (x, y), weight in direct.items():
                            low_sum = sum(q[i] * (a + b) for i, (a, b) in enumerate(zip(x, y)))
                            assert weight == model[terminal_states[low_sum]]
                            checks += 1
    print(f"{checks} exact locked endpoint moment transfers against greedy reflected words.")


if __name__ == "__main__":
    main()
