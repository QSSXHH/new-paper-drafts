from collections import Counter
from fractions import Fraction as Q
from math import gcd, lcm


congruences = 0
for lag in range(-18, 19):
    if lag == 0:
        continue
    for difference in range(-11, 12):
        if difference == 0:
            continue
        divisor = gcd(difference, lag)
        for phase_index in range(-44, 45):
            choices = sum(
                (difference * harmonic - phase_index) % abs(lag) == 0
                for harmonic in range(-10, 11)
            )
            if phase_index % divisor:
                assert choices == 0
            else:
                assert choices <= 1 + 20 * divisor // abs(lag)
            congruences += 1

grids = 0
for q in range(1, 24):
    for other_q in range(1, 24):
        differences = Counter(
            (Q(a, q) - Q(b, other_q)) % 1
            for a in range(q)
            for b in range(other_q)
        )
        assert len(differences) == lcm(q, other_q)
        assert set(differences.values()) == {gcd(q, other_q)}
        grids += 1

print(f"Congruence counts: {congruences}; numerator difference grids: {grids}")

for target in (1, 2, 5, 20, 1000):
    width = 2**80 * (target + 1)
    cutoff = Q(width, 4)
    modes = 20 * (target + 1)
    assert (width - cutoff) / 2 > 4 * target + 40
    assert width - modes > 4 * target + 40
    assert width + 3 * cutoff > 2 * modes + 2**66 + 100
    assert width - cutoff > 3 * target + 70
    assert Q(width, 10) > 62 + 3 * target
    assert Q(1, 5) + Q(1, 4) + 3 * Q(24, 100) - 1 > Q(16, 100)
    print(f"All strict log budgets pass for target B={target}")
