from fractions import Fraction as Q


frontier = Q(5, 24)
start = Q(203, 1000)
mid = Q(737, 2000)
tau = Q(547, 500)
zeta = Q(1, 100_000)
max_tail = (frontier - start) / 200
max_width_exp = frontier + Q(1, 10_000)
max_low_exp = frontier + Q(1, 20_000)

# Uniform geometry margins. The last inequality permits the division
# into dyadic levels of rational height without an alternative lower arc.
assert max_width_exp + 3 * max_low_exp < 1
assert tau * max_width_exp + (tau + 2) * max_low_exp < 1
assert tau * max_width_exp + (tau + 1) * mid < 1
assert Q(1, 2) - mid - frontier / 2 > 0
assert (3 * tau + 1) * frontier < 1
assert 4 * frontier < 1

# At sigma = 3/4 the two classical fixed-modulus density curves meet.
# Their exponent plus sigma is increasing below the meeting point,
# and decreasing on [3/4,4/5] at every permitted dyadic height.
assert 1 - 3 * (2 * frontier) / Q(5, 4) ** 2 > 0
assert 1 - 6 * mid / Q(7, 5) ** 2 < 0
assert Q(11, 20) + Q(2, 5) * (2 * frontier) < Q(3, 4)

# The bad-modulus bound in height p is F(p) plus max(0, linear term).
# The upper bound on F'(p) also works after adding the linear term.
derivative_numerator = -1 + 2 * max_tail + 4 * frontier + 4 * zeta
assert derivative_numerator < 0
assert (
    derivative_numerator * (1 - max_tail) / (1 - 2 * mid) ** 2
    - Q(1, 2)
    + tau
    + 1
    < 0
)
max_bad_cost = (
    (2 * frontier - mid + 2 * zeta) / (1 - 2 * mid - 2 * max_tail)
    - mid / 2
)
assert max_bad_cost < -Q(9, 10_000)
assert (2 * frontier - mid + 2 * zeta) / (2 - 4 * mid - 4 * max_tail) < Q(1, 5)
assert zeta - 2 * max_tail / 100 > 0

# Coefficient of (5/24-beta) in the worst low-real-part exponent:
# beta + p/10 + 3a/5 + 2lambda at p = 2beta+a, lambda=a/100.
low_zero_margin = Q(6, 5) - (Q(1, 10) + Q(3, 5) + Q(1, 50)) / 200
assert low_zero_margin > 0

for beta in [start, Q(207, 1000), frontier - Q(1, 10**12)]:
    tail = (frontier - beta) / 200
    top = 2 * beta + tail
    assert mid < top < 2 * frontier
    assert beta + top / 10 + 3 * tail / 5 + 2 * tail / 100 < Q(1, 4)
    print(f"beta={beta}: top={top}, clean low-zero margin={low_zero_margin * (frontier-beta)}")

print(f"uniform bad-height bound: {max_bad_cost}")
print("All uniform strict bounds and representative dyadic budgets pass.")
