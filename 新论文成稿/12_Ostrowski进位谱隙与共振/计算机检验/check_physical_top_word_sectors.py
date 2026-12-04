"""Exact finite checks of the physical top-word sectors."""

from collections import Counter, defaultdict
from math import gcd
from pathlib import Path
from runpy import run_path


geometry = run_path(str(Path(__file__).with_name("check_moving_g_digit_colours.py")))
Parameter = geometry["Parameter"]
plus, scale = geometry["plus"], geometry["scale"]
quadratic_floor = geometry["quadratic_floor"]


def check_target(parameter, j, a, k, g, counts):
    target = parameter.q[k] - 1
    target -= target % 2
    assert parameter.q[k - 1] <= target < parameter.q[k]
    determinant = (-1) ** (j - 1)
    hq = determinant * (parameter.p[j] - parameter.p[j - 1])
    hp = -determinant * (parameter.q[j] - parameter.q[j - 1])
    defect = [(1 - hq * q - hp * p) % g for q, p in zip(parameter.q, parameter.p)]
    assert not any(defect[j:a])
    words = [parameter.word(n, k) for n in range(target + 1)]
    residual = []
    for n, word in enumerate(words):
        V = sum(q * d for q, d in zip(parameter.q, word[:j]))
        P = sum(p * d for p, d in zip(parameter.p, word[:j]))
        base = sum(word[:j]) + hq * (n % g - V) + hp * (parameter.floor(n) % g - P)
        top = sum(d * c for d, c in zip(word[a:], defect[a:k])) % g
        assert (base + top) % g == sum(word) % g
        residual.append(top)
        counts["exact one-leg residue formulas"] += 1

    top_cells = defaultdict(list)
    runs = []
    for n in range(target + 1):
        other = target - n
        top_cells[(tuple(words[n][a:]), tuple(words[other][a:]))].append(n)
        pair = residual[n], residual[other]
        if not runs or runs[-1][2] != pair:
            runs.append((n, n, pair))
        else:
            first, _, _ = runs.pop()
            runs.append((first, n, pair))
    assert len(top_cells) <= 2 * ((target + 1) // parameter.q[a - 1] + 2)
    assert sum(right - left + 1 for left, right, _ in runs) == target + 1
    for cell in top_cells.values():
        assert cell[-1] - cell[0] + 1 == len(cell)
        assert len({(residual[n], residual[target - n]) for n in cell}) == 1
    counts["common high-word intervals"] += len(top_cells)
    counts["coalesced physical sector intervals"] += len(runs)

    if g == 2 and a + 2 < k - 1:
        full_fibres = defaultdict(list)
        for n in range(parameter.q[k - 1]):
            full_fibres[tuple(words[n][a + 2:])].append(n)
        for fibre in full_fibres.values():
            start = fibre[0]
            assert len(fibre) == fibre[-1] - start + 1 > 2 * parameter.q[a]
            assert residual[start] != residual[start + parameter.q[a]]
        counts["mandatory sector changes after one exceptional cap"] += len(full_fibres)

    for left, right, pair in runs:
        for n in {left, (left + right) // 2, right}:
            v = target - n
            assert target - right <= v <= target - left
            assert (residual[n], residual[target - n]) == pair
            angle = plus(parameter.angle(target + 1, g), scale(parameter.angle(v, g), -1))
            assert plus(angle, (-quadratic_floor(angle, parameter.rad), 0)) == parameter.angle(n, g)
            for mod in (5, 7, 11):
                if gcd(mod, g * target) != 1:
                    continue
                for b in range(g):
                    if gcd(b * (target - b), g) != 1:
                        continue
                    p_join = target + mod * ((b - target) * pow(mod, -1, g) % g)
                    v_join = target + mod * ((-b) * pow(mod, -1, g) % g)
                    assert (n % g == b and n % mod == target % mod) == ((n - p_join) % (g * mod) == 0)
                    assert (v % g == (target - b) % g and v % mod == target % mod) == (
                        (v - v_join) % (g * mod) == 0
                    )
                    counts["joint original prime and switch CRT checks"] += 1


def main():
    counts = Counter()
    j, a = 2, 7
    for g in (2, 3):
        parameter = Parameter.with_prefix((1, 1) + (g,) * 4 + (1,), (g,))
        for H in range(1, 7 if g == 2 else 5):
            check_target(parameter, j, a, a + H, g, counts)
    for item, n in counts.items():
        assert n > 0
        print(f"{item}: {n}")


if __name__ == "__main__":
    main()
