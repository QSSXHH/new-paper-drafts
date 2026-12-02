"""Check strict finite-type transfer and ordinary-base margins exactly."""

from fractions import Fraction


def require(condition, context):
    if not condition:
        raise AssertionError(context)


def joint_endpoint(tau):
    return min(
        Fraction(1, 5),
        (tau + 3) / (11 * tau + 9),
        1 / (2 * tau + 2),
        1 / (3 * tau + 1),
    )


def parameter_gaps(tau, beta, endpoint):
    step = min(beta, endpoint - beta) / 100
    upsilon = nu = beta + step
    kappa = beta + 2 * step
    v = 2 * beta + step
    eta_base = kappa_base = beta + step
    return {
        "smoothing": nu - beta,
        "frequency tail": kappa - nu,
        "Vaughan cutoff": Fraction(2, 5) - v,
        "low below cutoff": v - upsilon,
        "first term": upsilon / 2,
        "second term": Fraction(1, 2) - v - beta / 2,
        "third term": 1 / (tau + 1) - v / 2 - tau * beta / (tau + 1),
        "fourth term": (
            Fraction(1, 2) + 1 / (tau + 1) - 2 * v - beta
            - kappa * (tau / (tau + 1) - Fraction(1, 2))
        ),
        "high complement": v / 2 - beta,
        "window discrepancy": 1 / tau - beta,
        "low size": 1 - kappa - 3 * upsilon,
        "low plane penalty": 1 - tau * kappa - (tau + 1) * upsilon,
        "low overlap": 1 - tau * kappa - (tau + 2) * upsilon,
        "diagonal completion": upsilon - beta,
        "base localization": eta_base - beta,
        "base collision term": 1 - tau * kappa_base - (2 * tau + 1) * eta_base,
    }


def main():
    print("Finite-type plane covering and dyadic collision parameters")
    print("Command: python -I check_chen_plane_cover_finite_type.py")
    tests = 0
    for tau in map(Fraction, ("1", "21/20", "7/6", "3/2", "2", "3")):
        endpoint = joint_endpoint(tau)
        for denominator in (2, 19, 101, 1001):
            beta = endpoint * (denominator - 1) / denominator
            for name, gap in parameter_gaps(tau, beta, endpoint).items():
                require(gap > 0, (tau, beta, name, gap))
            tests += 1
        print(f"tau={tau}, joint endpoint={endpoint}")
    print("Exact choices checked below the endpoints:", tests)
    print("Result: PASS")


if __name__ == "__main__":
    main()
