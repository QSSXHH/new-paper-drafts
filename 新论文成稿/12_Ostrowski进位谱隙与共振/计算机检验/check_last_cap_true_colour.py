"""Check exact colours after one exceptional last or penultimate cap."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path


tools = run_path(str(Path(__file__).with_name("check_moving_g_digit_colours.py")))
Parameter = tools["Parameter"]


def check_target(alpha, target, j, k, exceptional, totals):
    assert alpha.q[k - 1] <= target < alpha.q[k] and target % 2 == 0
    assert alpha.caps[exceptional] == 1
    assert all(
        cap % 2 == 0
        for i, cap in enumerate(alpha.caps[j:k], j)
        if i != exceptional
    )
    b = alpha.q[j] - alpha.q[j - 1]
    d = alpha.p[j] - alpha.p[j - 1]
    det = (-1) ** (j - 1)
    words = [alpha.word(n, k) for n in range(target + 1)]
    floors = [alpha.floor(n) for n in range(target + 1)]
    corrections, seen = [], defaultdict(set)
    for n, word in enumerate(words):
        low = word[:j]
        V = sum(q * digit for q, digit in zip(alpha.q, low))
        P = sum(p * digit for p, digit in zip(alpha.p, low))
        baseline = (sum(low) + det * (d * (n - V) - b * (floors[n] - P))) % 2
        correction = sum(
            (1 - det * (d * alpha.q[i] - b * alpha.p[i])) * word[i]
            for i in range(exceptional + 1, k)
        ) % 2
        assert sum(word) % 2 == (baseline + correction) % 2
        corrections.append(correction)
        if n % 2:
            other = target - n
            before = tuple(words[other][:j])
            key = tuple(low), before, floors[n] % 2, floors[other] % 2, floors[n] + floors[other]
            seen[key].add((sum(word) % 2, sum(words[other]) % 2))
            if exceptional == k - 1 and word[-1]:
                totals["active exceptional last cap on odd physical integers"] += 1
        totals["single-leg finite corrections"] += 1

    if exceptional == k - 1:
        assert not any(corrections)
        assert all(len(colours) == 1 for colours in seen.values())
        totals["one-colour true pieces with odd final cap"] += len(seen)
    elif exceptional == k - 2:
        assert corrections == [word[-1] % 2 for word in words]
        changed = {n for n in range(target + 1) if corrections[n] or corrections[target - n]}
        assert changed.issubset({0, 1, target - 1, target})
        totals["penultimate reflected corrections in end points"] += len(changed)

    ordinary_pieces = defaultdict(set)
    for n in range(target + 1):
        other = target - n
        key = tuple(words[n][:j]), tuple(words[other][:j]), floors[n] + floors[other]
        diagonal = (sum(words[n]) + sum(words[other]) - corrections[n] - corrections[other]) % 2
        ordinary_pieces[key].add(diagonal)
    assert all(len(phases) == 1 for phases in ordinary_pieces.values())
    totals["ordinary angle pieces with constant corrected diagonal"] += len(ordinary_pieces)

    physical_cells = defaultdict(list)
    for n in range(target + 1):
        key = tuple(words[n][exceptional + 1:]), tuple(words[target - n][exceptional + 1:])
        physical_cells[key].append(n)
    for cell in physical_cells.values():
        assert cell[-1] - cell[0] + 1 == len(cell)
        assert len({(corrections[n], corrections[target - n]) for n in cell}) == 1
    totals["contiguous physical high-word cells"] += len(physical_cells)


def main():
    totals = Counter()
    j = 2
    for run in range(2, 7):
        r = j + run
        alpha = Parameter.with_prefix((1, 1) + (2,) * run + (1,), (2,))
        k = r + 1
        even = alpha.q[k] - 1
        check_target(alpha, even - even % 2, j, k, r, totals)
        k = r + 2
        even = alpha.q[k - 1]
        check_target(alpha, even + even % 2, j, k, r, totals)
        k = r + 4
        even = alpha.q[k - 1]
        check_target(alpha, even + even % 2, j, k, r, totals)
    for label, count in totals.items():
        assert count > 0
        print(f"{label}: {count}")


if __name__ == "__main__":
    main()
