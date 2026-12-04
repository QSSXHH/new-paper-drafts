"""Reproduce the six-state probability generating function.

The cap is constant and the boundary at the upper end is sent to infinity.
The rare-event limit itself is proved by return excursions in the manuscript.
"""

from decimal import Decimal as D, localcontext


def multiply(left, right):
    return [
        [sum(x * y for x, y in zip(row, col)) for col in zip(*right)]
        for row in left
    ]


def generating_function(cap, length, z):
    both_positive, rare = 0, 5
    tau = D(2) / (cap + D(cap * cap + 4).sqrt())
    eta = tau / (1 + tau)
    width = [1 / tau - eta, 1 / tau, eta, 1 - eta, 1 / tau - 1 + eta, 1 - eta]
    counts = [
        [cap - 2, 2, cap - 1, 0, 0, 0],
        [cap - 2, 2, cap - 1, 0, 0, 1],
        [0, 0, 0, 1, 0, 0],
        [0, 0, 0, 0, 1, 0],
        [cap - 3, 2, cap - 2, 0, 0, 2],
        [0, 0, 0, 0, 1, 0],
    ]
    transfer = [
        [tau * multiplicity * width[j] / width[i] for j, multiplicity in enumerate(row)]
        for i, row in enumerate(counts)
    ]
    for row in transfer:
        assert abs(sum(row) - 1) < D("1e-45")
        row[rare] *= z
    position = [[D(i == both_positive) for i in range(6)]]
    while length:
        if length % 2:
            position = multiply(position, transfer)
        length //= 2
        transfer = multiply(transfer, transfer)
    return sum(position[0])


if __name__ == "__main__":
    with localcontext() as context:
        context.prec = 60
        for cap in (32, 64, 128, 256, 512):
            errors = []
            for z in (D(-1), D(0), D("0.5"), D(1)):
                actual = generating_function(cap, cap**3 // 2, z)
                errors.append(abs(actual - (z - 1).exp()))
            assert max(errors) < D(5) / cap
            print(f"cap {cap:3d}: max generating-function deviation {float(max(errors)):.8g}")
