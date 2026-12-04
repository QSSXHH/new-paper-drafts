"""Exact checks of the exponent margins and residue geometry in Section 16."""

from fractions import Fraction
from math import isqrt

Q = Fraction


def check_exponents():
    theta_prime = Q("0.9996")
    theta_switch = Q("0.98")
    joined_modulus = Q("0.4991")
    conductor_cutoff = Q("0.01")
    min_factor = Q("0.08")
    log_band_loss = Q("0.0005")
    assert joined_modulus < theta_prime - Q(1, 2)
    assert conductor_cutoff / min_factor < theta_switch - Q(1, 2)
    assert log_band_loss < min_factor * (1 - theta_switch)
    assert min(conductor_cutoff, min_factor/2, Q(1, 2)-joined_modulus) > log_band_loss

    eta = Q(1, 6)
    exponent_margin = min(Q(1, 4), Q(1, 2)-Q(5, 2)*eta)
    assert exponent_margin == Q(1, 12)
    assert exponent_margin*Q(3, 4) == Q(1, 16)
    print("Short CRT power margin:", Q(1, 2)-joined_modulus-log_band_loss)
    print("eta=1/6: inversion margin and relative margin", exponent_margin, exponent_margin*Q(3, 4))


def check_fixed_cap_system():
    # A finite model of the exact word geometry. The theorem's early
    # exponent applies in the large-shell limit, not at these depths.
    shells = ((30, 625, 2), (780, 15625, 5))
    caps = [2]*shells[-1][1]
    for j, k, defect in shells:
        caps[j:j+defect] = [3]*defect
        caps[k-defect:k-1] = [3]*(defect-1)
    q_prev, q_now = 0, 1
    denominators = [q_now]
    for cap in caps:
        q_prev, q_now = q_now, cap*q_now+q_prev
        denominators.append(q_now)
    for j, k, defect in shells:
        target = 2*((denominators[k]-1)//2)
        assert denominators[k-1] <= target < denominators[k]
        assert all(c == 2 for c in caps[j+defect:k-defect-1])
        assert sum(c % 2 for c in caps[k-defect:k-1]) == defect-1
        print("Fixed-cap shell (j,k,J,active top defects):", j, k, defect, defect-1)


def floor_alpha(m):
    return isqrt(2*m*m)-m


def folded_angle_below(m, endpoint):
    # {m(sqrt(2)-1)/2} < endpoint, using exact squaring.
    whole = floor_alpha(m)//2
    bound = m+2*whole+2*endpoint
    return 2*m*m*bound.denominator**2 < bound.numerator**2


def check_pell_seam():
    target = 20486
    window = Q(1, 20)
    right_mass = window/64
    center = Q(1, 2)
    left = center-window+right_mass
    right = center+right_mass
    assert not folded_angle_below(target+2, Q(1, 8))
    assert folded_angle_below(target+2, Q(3, 8))
    counts = [0, 0]
    for n in range(1,target,2):
        if folded_angle_below(n+1, left) or not folded_angle_below(n+1, right):
            continue
        right_side = not folded_angle_below(n+1, center)
        first_colour = (n+floor_alpha(n+1)) % 2
        second_leg = target-n
        second_colour = (second_leg+floor_alpha(second_leg+1)) % 2
        assert second_colour == 0
        assert first_colour == 1-right_side
        counts[int(right_side)] += 1
    assert counts == [507,6], counts
    print("Pell window: excluded left and compatible right", *counts)


if __name__ == "__main__":
    check_exponents()
    check_fixed_cap_system()
    check_pell_seam()
