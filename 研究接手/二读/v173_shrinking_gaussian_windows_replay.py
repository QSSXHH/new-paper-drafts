from fractions import Fraction
from math import exp, factorial, log, sqrt


def cutoff(k, n):
    if k < 0 or k > n:
        return Fraction(0)
    return min(Fraction(1), Fraction(2 * (n - k), n))


def hermite_values(a, n):
    values = [Fraction(1), Fraction(a)]
    for k in range(1, n):
        values.append(a * values[-1] - k * values[-2])
    return values


def hermite_polynomials(n):
    polys = [[Fraction(1)], [Fraction(0), Fraction(1)]]
    for k in range(1, n):
        polys.append([Fraction(0)] + polys[-1])
        for j, value in enumerate(polys[-3]):
            polys[-1][j] -= k * value
    return polys


exact_checks = 0
for n in (4, 7, 10, 16, 24, 40):
    polys = hermite_polynomials(n + 2)
    for a in (Fraction(0), Fraction(1, 3), Fraction(-1, 3), Fraction(1, 2), Fraction(1)):
        h = hermite_values(a, n + 2)
        coefficients = [cutoff(k, n) * h[k] / factorial(k) for k in range(n + 1)]
        residual = [Fraction(0)] * (n + 2)
        for k, coefficient in enumerate(coefficients):
            residual[k + 1] += coefficient
            residual[k] -= a * coefficient
            if k:
                residual[k - 1] += k * coefficient

        for k, coefficient in enumerate(residual):
            lower = k * (cutoff(k - 1, n) - cutoff(k, n)) * h[k - 1] if k else Fraction(0)
            upper = (cutoff(k + 1, n) - cutoff(k, n)) * h[k + 1]
            assert coefficient == (lower + upper) / factorial(k)
            exact_checks += 1

        polynomial = [
            sum(coefficients[k] * polys[k][j] for k in range(j, n + 1))
            for j in range(n + 1)
        ]
        multiplied = [
            (polynomial[j - 1] if j else 0) - a * (polynomial[j] if j <= n else 0)
            for j in range(n + 2)
        ]
        assert multiplied == [
            sum(residual[k] * polys[k][j] for k in range(j, n + 2))
            for j in range(n + 2)
        ]

min_mass = float("inf")
max_variance = 0.0
for n in (8, 16, 32, 64, 128, 256, 512):
    for location in (-0.25, -0.125, 0, 0.125, 0.25):
        a = location * sqrt(n)
        h = [1.0, a]
        for j in range(1, n + 2):
            h.append((a * h[-1] - sqrt(j) * h[-2]) / sqrt(j + 1))
        norm = sum((float(cutoff(k, n)) * h[k]) ** 2 for k in range(n + 1))
        wing = 0.0
        for k in range(n + 2):
            lower = sqrt(k) * float(cutoff(k - 1, n) - cutoff(k, n)) * h[k - 1] if k else 0.0
            upper = sqrt(k + 1) * float(cutoff(k + 1, n) - cutoff(k, n)) * h[k + 1]
            wing += (lower + upper) ** 2
        min_mass = min(min_mass, norm / (sqrt(n) * exp(a * a / 2)))
        max_variance = max(max_variance, n * wing / norm)

budget_checks = 0
for t in (10_000, 100_000, 1_000_000, 10_000_000, 100_000_000):
    n = int(t / (256 * log(t + 2)))
    m = 4 * n + 2
    assert log(m) + (5 + 3 * m) * log(t) < t / 8
    assert t**3 > m * t
    budget_checks += 1

print("Exact recurrence coefficients:", exact_checks)
print("Minimum sampled normalized central mass:", round(min_mass, 9))
print("Maximum sampled scaled variance:", round(max_variance, 9))
print("Log-budget samples:", budget_checks)
