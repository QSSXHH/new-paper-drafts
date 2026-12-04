"""Check the recurrence kernel for periodic Zeckendorf position weights."""
from math import gcd
from itertools import product


def lucas(index):
    current, following = 2, 1
    for _ in range(index):
        current, following = following, current + following
    return current


def has_nonzero_periodic_solution(period, modulus):
    for previous, current in product(range(modulus), repeat=2):
        initial = (previous, current)
        if initial == (0, 0):
            continue
        for _ in range(period):
            previous, current = current, (previous + current) % modulus
        if (previous, current) == initial:
            return True
    return False


for period, modulus in product(range(1, 17), range(2, 26)):
    determinant = lucas(period) if period % 2 else lucas(period) - 2
    assert has_nonzero_periodic_solution(period, modulus) == (
        gcd(determinant, modulus) != 1
    )
print("384 periodic recurrence cases agree with the Lucas coprimality test.")


# Physical positions start at q_1=1, q_2=2. The initial q_0=1
# has digit zero in the Fibonacci numeration used in the proof.
denominators = [1, 1, 2]
while denominators[-1] <= 8192:
    denominators.append(denominators[-1] + denominators[-2])
carrier_by_class = [denominators[3] % 2, denominators[1] % 2, denominators[2] % 2]
for integer in range(8192):
    remaining = integer
    counts = [0, 0, 0]
    for j in range(len(denominators) - 1, 0, -1):
        value = denominators[j]
        if value <= remaining:
            counts[j % 3] += 1
            remaining -= value
    assert remaining == 0
    assert sum(a * b for a, b in zip(counts, carrier_by_class)) % 2 == integer % 2
print("8192 exact Zeckendorf counts verify the modulo-2 recurrence carrier.")
