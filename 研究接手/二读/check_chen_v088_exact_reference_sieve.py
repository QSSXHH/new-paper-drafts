"""Replay integer-block identities and exponent margins for exact transfer."""

from fractions import Fraction
from itertools import groupby


def system(maximum_depth):
    caps = tuple(range(2, maximum_depth + 2))
    denominators = [1]
    previous = 0
    for cap in caps:
        updated = cap * denominators[-1] + previous
        previous = denominators[-1]
        denominators.append(updated)
    return caps, denominators


def greedy(n, depth, caps, denominators):
    digits = [0] * depth
    for i in reversed(range(depth)):
        digits[i], n = divmod(n, denominators[i])
        assert digits[i] <= caps[i]
    assert n == 0
    assert all(digits[i] < caps[i] or digits[i - 1] == 0 for i in range(1, depth))
    return tuple(digits)


def check_high_words():
    caps, q = system(7)
    block_count = 0
    partial_checks = 0
    shift_checks = 0
    for d in range(2, 8):
        words = [greedy(n, d, caps, q) for n in range(q[d])]
        offsets = range(1, d)
        for b in offsets:
            suffixes = [word[b:] for word in words]
            blocks = []
            location = 0
            seen = set()
            for suffix, labels in groupby(suffixes):
                size = sum(1 for _ in labels)
                expected = q[b - 1] if suffix[0] == caps[b] else q[b]
                assert size == expected
                assert suffix not in seen
                seen.add(suffix)
                blocks.append((location, location + size))
                location += size
            assert location == q[d]
            block_count += len(blocks)

            for n_max in (q[d - 1], (q[d - 1] + q[d]) // 2, q[d] - 1):
                cut = n_max + 1
                assert sum(start < cut < end for start, end in blocks) <= 1
                assert (1 + n_max // q[d - 1]) * q[d - 1] <= 2 * cut
                partial_checks += 1
                if d >= 7:
                    continue
                boundaries = [start for start, _ in blocks if 0 < start <= n_max]
                for shift in sorted({1, 2, min(q[b - 1], n_max)}):
                    crossed = {
                        n
                        for boundary in boundaries
                        for n in range(max(0, boundary - shift), min(boundary, cut - shift))
                    }
                    changed = {
                        n for n in range(cut - shift) if suffixes[n] != suffixes[n + shift]
                    }
                    assert changed == crossed
                    assert len(changed) <= len(boundaries) * shift
                    switched = {
                        n
                        for n in range(cut - shift)
                        if suffixes[n_max - n] != suffixes[n_max - n - shift]
                    }
                    assert switched == {n_max - shift - n for n in crossed}
                    shift_checks += 1
    return block_count, partial_checks, shift_checks


def check_margins():
    s_max = Fraction(1, 10**10)
    angle = Fraction(1, 10**5 * 1280)
    prime = Fraction(1, 10**6)
    shift = Fraction(1, 4)
    terminal = Fraction(6, 10**10)
    slacks = {
        "integer shift counts": shift - s_max,
        "vdC diagonal normalized by squared angle mass": shift - 2 * s_max,
        "carry discrepancy": shift - s_max,
        "truncated BV discrepancy, conservative": 1 - shift - s_max,
        "terminal above the Haar cutoff": shift - terminal,
        "exterior omission of two prime residues": prime - s_max,
        "angular discarded subarcs": angle - 2 * s_max,
        "near integral relative restoration power of D": Fraction(1, 2),
    }
    assert all(value > 0 for value in slacks.values())
    return slacks


if __name__ == "__main__":
    blocks, truncations, shifts = check_high_words()
    print(f"Exact high-word blocks: {blocks}")
    print(f"Exact last-partial and shell truncations: {truncations}")
    print(f"Exact shift-boundary and reflected-shift checks: {shifts}")
    for name, value in check_margins().items():
        print(f"{name}: {value}")
    print("PASS")
