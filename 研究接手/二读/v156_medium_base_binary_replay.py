"""Directed integer bounds for the two Fourier transfers in bases 64 and 100."""

from fractions import Fraction
from math import factorial

import numpy as np

from v155_decimal_carry_transfer_replay import atan_approx, ceil_sqrt


SLICES = 4096
SCALE = 1 << 20
FINE = 1 << 64
ENVELOPE_GRID = 65536


def ceiling_divide(a, b):
    return (a + b - 1) // b


def roots(count):
    pi = 16 * atan_approx(5, 32) - 4 * atan_approx(239, 16)
    assert Fraction(16, 65 * 5**65) + Fraction(4, 33 * 239**33) < Fraction(1, 1 << 120)
    x = 2 * pi / count
    assert 0 < x < Fraction(1, 10000)
    assert x**10 / factorial(10) < Fraction(1, 1 << 120)
    step_re = round(FINE * sum((-1)**j * x**(2*j) / factorial(2*j)
                               for j in range(5)))
    step_im = round(FINE * sum((-1)**j * x**(2*j+1) / factorial(2*j+1)
                               for j in range(5)))
    # At most 4/FINE local error and < 8*count/FINE accumulated error.
    assert Fraction(8 * count, FINE) < Fraction(1, 100*SCALE)
    table = np.empty((2, count), dtype=np.int64)
    unit = FINE // SCALE
    re, im = FINE, 0
    for j in range(count):
        table[:, j] = ((re + unit//2) // unit, (im + unit//2) // unit)
        re, im = (
            (re*step_re - im*step_im + FINE//2) // FINE,
            (re*step_im + im*step_re + FINE//2) // FINE,
        )
    return table


def verify(base):
    period = 2 * base * SLICES
    root = roots(period)
    digits = np.arange(base)
    lengths = np.arange(base+1)
    gram_bound = 0
    weighted_difference = -(1 << 62)
    for offset in range(0, SLICES+1, 64):
        j = np.arange(offset, min(offset+64, SLICES+1))
        position = digits[None, :] * SLICES + j[:, None]
        re, im = root[:, (2 * position[..., None] * digits) % period]

        full_re, full_im = re.sum(axis=-1), im.sum(axis=-1)
        # F_{b,f} uses all but digit f. Reflection pairs f and b-1-f.
        omit_re = full_re[..., None] - re[..., :base//2]
        omit_im = full_im[..., None] - im[..., :base//2]
        # Each root coordinate is within .51 units. The Euclidean error
        # in the sum of base-1 roots is therefore less than base units.
        abs_omit = ceil_sqrt(omit_re**2 + omit_im**2) + base
        f_upper = ceiling_divide(abs_omit, base-1)
        w_pos = SCALE + root[1, position] + 1
        w_t = SCALE + root[1, base*j] - 1
        weighted = ceiling_divide(f_upper*w_pos[..., None], SCALE).sum(axis=1)
        worst = int((4 * weighted - 11*w_t[..., None]).max())
        weighted_difference = max(weighted_difference, worst)

        # An interval of length r has Fourier magnitude |D_r|. For each
        # carry the missing digits remove at most two terms across the
        # two complementary intervals. All successive lengths occur.
        warm_re = np.concatenate((np.zeros(position.shape+(1,), dtype=np.int64),
                                  re.cumsum(axis=-1)), axis=-1)
        warm_im = np.concatenate((np.zeros(position.shape+(1,), dtype=np.int64),
                                  im.cumsum(axis=-1)), axis=-1)
        d_upper = ceil_sqrt(warm_re**2 + warm_im**2) + lengths
        together = d_upper[..., 1:] + d_upper[..., -2::-1]
        rms = ceil_sqrt(ceiling_divide((together**2).sum(axis=-1), base))
        g_upper = np.minimum(SCALE, ceiling_divide(rms+2*SCALE, base-2))
        gram_bound = max(gram_bound, int(g_upper.sum(axis=-1).max()))

    # For H(t)=sum_a F((a+t)/base) w((a+t)/base) - (11/4) w(t),
    # |H'| <= 4*base+14 by centering the exponential frequencies.
    # For the scalar envelope on the Gram factor the Lipschitz bound
    # is 2*base as a function of frequency. Sum one mesh displacement
    # and the extra radius 1/(base*ENVELOPE_GRID).
    assert Fraction(weighted_difference, 4*SCALE) + Fraction(4*base+14, 2*SLICES) < 0
    gram_certificate = (Fraction(gram_bound, SCALE)
                        + 2*base*(Fraction(1, 2*SLICES)+Fraction(1, ENVELOPE_GRID)))
    assert gram_certificate < Fraction(15, 2)

    # Exponent margin for the two genuine prime legs, cleared to integer
    # powers. This is gamma + 3/4 - (3/2) alpha - log_b(11/4)>1/500.
    power = 500*base
    assert (11**power * (base-1)**(750*base-500)
            < 4**power * base**(374*base) * (base-2)**(500*(base-1)))
    row_norm = (base-1)**2 + (base-1)*(base-2)**2
    assert (row_norm**(500*base)
            < base**(501*base) * (base-2)**(1000*(base-1)) * (base-1)**1000)
    assert 15**200 < 2**200 * base**98
    print(f"base={base} exact weighted difference {weighted_difference}/{4*SCALE}, "
          f"Gram transfer upper {gram_certificate} = {float(gram_certificate):.8f}",
          flush=True)


def main():
    for base in (64, 100):
        verify(base)


if __name__ == "__main__":
    main()
