"""Check the strict rational power margins for the periodic thin-arc sieve."""

from fractions import Fraction


def margin(name, estimate, limit):
    slack = Fraction(limit) - Fraction(estimate)
    assert slack > 0, (name, estimate, limit)
    print(f"{name:<53} slack={slack} ({float(slack):.8g})")


def main():
    p = Fraction("0.00001")
    s0 = Fraction("0.0000000001")
    chi = Fraction("0.9999")
    phase_gain = p / 256

    margin("prime omission versus upper cutoff", (1 + chi) / 2, 1 - p)
    margin("small prime branch short leg", 4 * p, Fraction(".3332") - Fraction(".333"))
    margin("full-square prime branch short leg", 4 * p, Fraction(".4992") - Fraction(".499"))
    margin("nested divisor margin, each ratio", 4 * p, Fraction(".0001"))
    for power in map(Fraction, (".9994", ".9995", ".9951")):
        margin(f"Type I period {power}", power + 4 * p, 1)

    for endpoint in map(Fraction, (".332", ".414")):
        margin(f"switch linear support m0={endpoint}",
               Fraction(".998") * endpoint + 4 * p, (1 - p) * endpoint)
        margin(f"switch full-phase support m0={endpoint}",
               Fraction(".998") * endpoint, Fraction(".999") * (1 - p) * endpoint)

    spacing_gain = Fraction(1, 1)
    unweighted_square_gain = spacing_gain / 4
    divisor_gain = unweighted_square_gain / 2
    final_joined_gain = divisor_gain / 2
    clipping_gain = Fraction(1, 128)
    clipped_joined_gain = final_joined_gain - 3 * clipping_gain
    assert (unweighted_square_gain, divisor_gain, final_joined_gain) == (
        Fraction(1, 4), Fraction(1, 8), Fraction(1, 16)
    )
    assert clipped_joined_gain == Fraction(5, 128)
    margin("retained versus discarded clipping saving", clipping_gain, clipped_joined_gain)
    margin("linear saving after log factors", phase_gain, p * clipping_gain)

    for name, s in (("native", s0), ("finer", 2 * s0)):
        print(f"Angular budget: {name}, s={s}")
        margin("physical cutoff P0 below P*", 2 * s, p)
        margin("auxiliary angular labels below pure height", 20 * s + 12 * p, 1)
        margin("separation for two reduced rational arcs", s + 16 * p, 1)
        margin("sum of linear errors across angular labels", 23 * s, phase_gain)
        margin("first boundary Cauchy-Schwarz contribution", 3 * s, Fraction("4.5") * s)
        margin("short boundary Cauchy-Schwarz contribution", (1 + s) / 2, 1 - 3 * s)
        margin("Fejer tails outside boundary width", 3 * s, (20 - 10) * s)
        margin("physical exceptional counts", 3 * s, Fraction(".01"))
        margin("optional conservative three-scale phase margin", 32 * s, phase_gain)

    print("All exponent comparisons passed exactly.")


if __name__ == "__main__":
    main()
