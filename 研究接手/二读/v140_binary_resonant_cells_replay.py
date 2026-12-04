# Exact checks for additive resonance on end-word cells.
from random import Random


def word(n, q, length):
    digits = []
    for _ in range(length):
        n, r = divmod(n, q)
        digits.append(r)
    return digits


def potential(u, v):
    return u - 2 * v + 3 * u * v


def cell_condition():
    rng = Random(140140)
    count = 0
    cells_seen = 0
    for q, length, memory in ((3, 5, 1), (3, 6, 2), (4, 4, 1), (5, 4, 1)):
        period = q**length
        resonance = q - 1
        for _ in range(5):
            offsets = rng.randrange(period), rng.randrange(period)
            reflections = rng.choice((0, 1)), rng.choice((0, 1))
            weights = rng.randrange(1, resonance + 1), rng.randrange(1, resonance + 1)
            cells = {}
            for n in range(period):
                key = [n % (q**memory * resonance)]
                statistic = 0
                for a, reflect, weight in zip(offsets, reflections, weights, strict=True):
                    wrap, value = divmod(n + a, period)
                    digits = word(value, q, length)
                    key.extend((wrap, tuple(digits[:memory]), tuple(digits[-memory:])))
                    if reflect:
                        digits = [q - 1 - x for x in digits]
                    local = 0
                    if memory == 1:
                        for u, v in zip(digits, digits[1:]):
                            local += 1 + weight * v + v * v - u * u
                    else:
                        for u, v, w in zip(digits, digits[1:], digits[2:]):
                            local += 1 + weight * w + potential(v, w) - potential(u, v)
                    statistic += local
                    expected = (
                        length - memory
                        + weight * (sum(digits) - sum(digits[:memory]))
                    )
                    if memory == 1:
                        expected += digits[-1] ** 2 - digits[0] ** 2
                    else:
                        expected += potential(*digits[-2:]) - potential(*digits[:2])
                    assert local == expected
                    assert (expected - weight * (value if not reflect else period - 1 - value)
                            - (length - memory)) % resonance == (
                                expected - weight * sum(digits) - (length - memory)
                            ) % resonance
                key = tuple(key)
                observed = statistic % resonance
                assert cells.setdefault(key, observed) == observed
                count += 1
            cells_seen += len(cells)
    print(f"Additive phases constant on {cells_seen} end-word cells in {count} shifted words.")


def ordinary_digit_example():
    n = 86034
    pair = 37361, 48673
    assert sum(pair) == n
    residues = []
    for q in (3, 4, 5, 7, 10):
        sums = [sum(word(p, q, 16)) for p in pair]
        mask = q - 1
        for p, total in zip(pair, sums, strict=True):
            assert p % mask == total % mask
        assert (sum(sums) - n) % mask == 0
        residues.append((q, *sums))
    print("Exact digit sums of the true pair:", residues)


if __name__ == "__main__":
    cell_condition()
    ordinary_digit_example()
