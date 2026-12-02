"""Check the rational margins in chen_quantitative_thin_overlap_section.tex."""

from decimal import Decimal, localcontext
from fractions import Fraction as F


def dec(value):
    with localcontext() as ctx:
        ctx.prec = 40
        result = Decimal(value.numerator) / Decimal(value.denominator)
    return str(result)


frequency = F(".000085")
et = F(".000135")
kernel = F(".000132")
absolute = F(".000063")
window = F(".000060")
erosion = F(".000070")
prime_cut = F(".99993")
switch_cut = F(".9999")

assert frequency + et == F(".000220")
assert et > kernel
assert frequency > erosion > absolute > window
assert 1 - prime_cut > absolute
assert 1 - switch_cut > absolute
assert kernel / 2 > absolute

small_level = F(".33295")
small_vaughan = F(".333445")
ratio = F(".00049")
small_period = 2 * small_vaughan + small_level
assert small_level > F(".3329")
assert small_period == F(".99984")
assert small_period + frequency == F(".999925")
assert 1 - small_period - frequency > kernel / 2
assert small_vaughan - small_level > ratio
assert small_vaughan > F(".33")

assert F(".33") - F(".05") - 2 * F(".05") - frequency - et > kernel
assert F(".05") / 2 > kernel
assert (ratio - frequency - et) / 2 > kernel

chi = F(".9999")
margin = F(".0006")
nested_margin = F(".00058")
cap = F(".499")
distinguished = F(".332")
first_u, nu, first_v = F(".0009"), F(".49965"), F(".49975")
low_end, high_start, offset = F(".16825"), F(".3327"), F(".0001")
assert prime_cut > chi
assert first_u > margin > nested_margin
assert small_level - distinguished == F(".00095") > margin
assert chi - 2 * cap - 2 * margin == F(".00070") > 0
assert chi - cap - distinguished - margin == F(".16830") > low_end
assert high_start > distinguished + margin
assert chi - cap - nu - 2 * margin == F(".00005") > 0
assert first_u + first_v + cap == F(".99965")
assert 1 - first_u - first_v - cap - frequency > kernel / 2
assert min(nu, first_v) - cap > ratio
assert high_start - low_end + offset < first_v
assert 3 * high_start < chi
second_period = 2 * high_start - low_end + cap + 2 * offset
assert second_period == F(".99635")
assert 1 - second_period - frequency > kernel / 2

rho = F(".00032")
gcd_cut = F(".00016")
assert rho < nested_margin and gcd_cut == rho / 2
assert rho / 2 > absolute and gcd_cut / 2 > absolute
wide = 2 * nested_margin + rho - 3 * gcd_cut
assert wide == F(".00100")
assert nested_margin > kernel
assert wide - frequency - et - 2 * F(".00028") > kernel
assert F(".00028") / 2 > kernel
assert (wide - frequency - et) / 2 > kernel

switch_start = F(".332")
switch_stop = 1 - F(".082") - switch_start
cell_width = (switch_stop - switch_start) / 12000
switch_ratios = []
for index in range(12000):
    left = switch_start + index * cell_width
    right = left + cell_width
    shorter = min(left, 1 - right)
    level = min(F(".498"), F(".998") * shorter)
    assert shorter >= switch_start
    switch_ratios.append(switch_cut * shorter - level)
switch_margin = min(switch_ratios)
assert switch_margin == F(".0006308") > ratio
assert switch_cut * switch_start > F(".33")

print(f"rotation harmonics through exponent {dec(frequency)}")
print(f"full-square minimum modulus ratio exponent {dec(ratio)}")
print(f"nested minimum W exponent {dec(wide)}")
print(f"small/large/second Type I period exponents {dec(small_period)}, "
      f"{dec(first_u + first_v + cap)}, {dec(second_period)}")
print(f"switched modulus ratio exponent at least {dec(switch_margin)} before dyadic losses")
print(f"oscillatory saving before logarithmic costs {dec(kernel / 2)}")
print(f"absolute error saving {dec(absolute)}; certified overlap exponent {dec(window)}")
print("All exponent margins passed in Fraction arithmetic.")
