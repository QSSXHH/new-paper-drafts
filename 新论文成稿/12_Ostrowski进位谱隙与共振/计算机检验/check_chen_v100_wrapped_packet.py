"""Exact reflected-word counts for wrapped packet carries on actual integer hosts."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from pathlib import Path
from runpy import run_path


reference = run_path(
    str(Path(__file__).with_name("check_chen_v088_true_reflection_width_chain.py"))
)
continuants = reference["continuants"]
irrational = reference["irrational"]
errors = reference["errors"]
digits = reference["digits"]
carry_state = reference["carry_state"]
offset_prefix = reference["offset_prefix"]
reflected_errors = reference["reflected_errors"]
width = reference["width"]


def setup(caps, real_depth, start, packet_start, packet_length, high, modulus):
    q, p = continuants(caps)
    alpha = irrational(caps, tail=5)
    error = errors(alpha, q, p)
    complement = [
        cap * (29 + (13 * i) % 34) // 100
        for i, cap in enumerate(caps[:real_depth])
    ]
    target = q[real_depth] - 1 - sum(m * q[i] for i, m in enumerate(complement))
    if target % 2:
        complement[0] += 1
        target -= 1
    assert q[real_depth - 1] <= target < q[real_depth]
    assert complement == digits(q[real_depth] - 1 - target, q[:real_depth + 1])
    seed = target // 3
    left = digits(seed, q[:real_depth + 1])
    right = digits(target - seed, q[:real_depth + 1])
    low_words = tuple(
        sum(word[i] * q[i] for i in range(start)) for word in (left, right)
    )
    initial = carry_state(q, offset_prefix(complement, q), start, low_words)
    delta = reflected_errors(error, complement)
    assert width(error, delta, start, initial).sign() > 0
    packet = range(packet_start, packet_start + packet_length)
    assert start <= packet.start < packet.stop <= high
    assert len(set(caps[packet.start:packet.stop])) == 1
    assert caps[packet.start] % modulus == 1
    return q, error, complement, delta, target, left, right, low_words, initial, packet


def exact_counts(caps, spec):
    depth, start, _, _, high, h = spec
    q, error, comp, delta, _, left, right, low_words, initial, packet = setup(
        caps, *spec
    )

    @lru_cache(None)
    def next_steps(i, state):
        cap = caps[i]
        a, b, left_flag, right_flag = state
        transitions = []
        for nb, lf, rf in product(range(4), range(2), range(2)):
            child = (b, nb, lf, rf)
            if width(error, delta, i + 1, child).sign() <= 0:
                continue
            paired_sum = b * cap + nb - comp[i] - a
            left_lo, left_hi = (1, cap - left_flag) if lf else (0, 0)
            right_lo, right_hi = (1, cap - right_flag) if rf else (0, 0)
            lo = max(left_lo, paired_sum - right_hi)
            hi = min(left_hi, paired_sum - right_lo)
            if i >= high:
                if left[i] + right[i] != paired_sum:
                    continue
                lo, hi = max(lo, left[i]), min(hi, left[i])
            if lo > hi:
                continue
            carry = b if i in packet else 0
            offset = paired_sum - cap * b + comp[i] if i in packet else 0
            for d in range(h):
                count = (hi - d) // h - (lo - 1 - d) // h
                if count:
                    transitions.append((child, carry, offset, d, count))
        return transitions

    frontier = {
        (initial, 0, low_words[0] % h, sum(left[:start]) % h): (1, 0, 0)
    }
    for i in range(start, depth):
        new = {}
        for (state, k, r, d), (n, low, high_offset) in frontier.items():
            for child, inc, offset, x, count in next_steps(i, state):
                key = (child, k + inc, (r + q[i] * x) % h, (d + x) % h)
                cand = (n * count, low + offset, high_offset + offset)
                old = new.get(key)
                if old is None:
                    new[key] = cand
                else:
                    new[key] = (old[0] + cand[0], min(old[1], cand[1]), max(old[2], cand[2]))
        frontier = new

    reduced = Counter()
    for (state, k, r, d), (n, low, high_offset) in frontier.items():
        if state[:2] == (1, 0):
            assert -6 <= low <= high_offset <= 6
            reduced[k, r, d] += n
    assert reduced
    return reduced


def brute_force(caps, spec):
    depth, start, _, _, high, h = spec
    q, _, comp, _, target, left, right, _, _, packet = setup(caps, *spec)
    frozen = offset_prefix(comp, q)
    expected = Counter()
    for n in range(target + 1):
        x = digits(n, q[:depth + 1])
        y = digits(target - n, q[:depth + 1])
        if (x[:start], y[:start], x[high:], y[high:]) != (
            left[:start], right[:start], left[high:], right[high:]
        ):
            continue
        k = 0
        for i in packet:
            labels = tuple(sum(w[j] * q[j] for j in range(i)) for w in (x, y))
            k += carry_state(q, frozen, i, labels)[1]
        expected[k, n % h, sum(x) % h] += 1
    return expected


def dominance_switch(counts, modulus):
    total = sum(counts.values())
    assert total > 0
    peak = max(counts.values())
    anchor = min(k for k, value in counts.items() if value == peak)
    for k in range(anchor, anchor + modulus + 1):
        lifts = {v: n for v, n in counts.items() if (v - k) % modulus == 0}
        best = min(lifts, key=lambda v: (-lifts[v], v))
        best_index = (best - k) // modulus
        if k > anchor and best_index != previous_index:
            old_lift = k + previous_index * modulus
            assert old_lift in lifts and old_lift != best
            assert min(lifts[old_lift], lifts[best]) * 8 >= sum(lifts.values())
            return old_lift, best
        previous_index = best_index
    raise AssertionError("A full return of the residue must change the maximizer index.")


def main():
    small = (6, 2, 2, 2, 5, 2)
    small_caps = [4, 4, 3, 3, 6, 6, 8, 8]
    brute = brute_force(small_caps, small)
    assert brute == exact_counts(small_caps, small)
    print(f"Brute force agrees with the width recurrence on {sum(brute.values())} points.")

    for depth, begin, length, h in ((57, 13, 26, 2), (92, 19, 48, 4), (104, 22, 52, 4)):
        spec = depth, 5, begin, length, depth - 3, h
        cap = h * (depth // (3 * h)) + 1
        caps = [
            cap if begin <= i < begin + length else max(h, h * ((i + 2) // h))
            for i in range(depth + 2)
        ]
        counts = exact_counts(caps, spec)
        groups = defaultdict(Counter)
        for (k, r, d), n in counts.items():
            groups[r, d][k] += n
        aggregate = Counter()
        for group in groups.values():
            aggregate.update(group)
        v, w = dominance_switch(aggregate, h)
        assert len(groups) == h**2
        minimum = 1000
        for group in groups.values():
            residue_mass = sum(n for k, n in group.items() if (k - v) % h == 0)
            assert min(group[v], group[w]) * 8 >= residue_mass > 0
            minimum = min(minimum, 1000 * min(group[v], group[w]) // residue_mass)
            assert abs(v - w) >= h and (v - w) % h == 0
            assert cap * abs(v - w) > 12
        print(
            f"D={depth}, m={length}, h={h}: {len(groups)} exact paired classes, "
            f"both switched lifts have at least {minimum}/1000 of their residue mass."
        )
    print("The packet sum offsets remain in [-6,6] on all counted terminal paths.")
    print("The count is a finite replay; the asymptotic rare-colour bound uses the proof.")


if __name__ == "__main__":
    main()
