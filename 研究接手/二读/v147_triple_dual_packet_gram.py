"""Replay the common dual shift and exact high-shell rectangle witness."""

from collections import Counter
from cmath import exp as complex_exp
from fractions import Fraction
from itertools import product
from math import ceil, exp, floor, gcd, isqrt, pi

from v135_triple_near_square import root_sum_remainder
from v143_triple_physical_shared import signed_table
from v146_triple_primitive_packet_bound import primitive_on_units


def additive_phase(theta):
    return complex_exp(2j * pi * float(theta))


def test_dual_poisson():
    """Numerical replay of Poisson using the self-dual Gaussian."""
    passed = 0
    max_error = 0.0
    for p, (a, b) in product([2, 3], [(5, 7), (7, 11), (5, 11)]):
        q = a * b
        length = p**5
        b_leg, z_leg, k_leg = signed_table(p)
        right = Counter()
        for (z, z_weight), (k, k_weight) in product(z_leg[10:25], k_leg[12:23]):
            right[z*k] += z_weight*k_weight
        inv_length = pow(length, -1, q)
        for d, short, order, centre, width in product(
            [-2, 1], [0, 4], [0, 1, 2], [Fraction(1, 8), Fraction(-3, 13)], [3, 7]
        ):
            f = primitive_on_units(b_leg[2:13], right, a, b, length*d, q*short)
            fourier = []
            for frequency in range(q):
                total = sum(float(weight)*additive_phase(Fraction((-frequency*r) % q, q))
                            for r, weight in f.items())
                fourier.append(total/q)
            step = p**order
            m_middle = q*centre
            m_half = Fraction(8*q, width)
            left = 0j
            for m in range(floor(m_middle-m_half), ceil(m_middle+m_half)+1):
                if m % step or (m//step) % p == 0:
                    continue
                gauss = exp(-pi*float(width*(Fraction(m,q)-centre))**2)
                left += fourier[m*inv_length % q]*gauss*additive_phase(Fraction(m*d,q))
            dual_step = p*step
            dual_modulus = length//dual_step
            middle = dual_step*d
            half = 8*dual_step*width
            right_side = 0j
            for h in range(middle-half,middle+half+1):
                value = float(f.get(dual_modulus*h % q,0))
                if not value:
                    continue
                difference = Fraction(h,dual_step)-d
                sign = p*int(h % p==0)-1
                gauss = exp(-pi*float(difference/width)**2)
                right_side += sign*value*gauss*additive_phase(-centre*difference)
            right_side /= dual_step*width
            error = abs(left-right_side)/max(1,abs(left),abs(right_side))
            assert error < 2e-12
            max_error = max(max_error,error)
            passed += 1
    return passed, max_error


def test_exact_folding():
    cases = 0
    for step, width, shift in product([2, 3, 4, 9], [2, 3, 5], [-2, 0, 2]):
        modulus = step*width
        masses = {h: (h*h+2*h+shift) % 7-3
                  for h in range(-modulus-1, modulus+2)}
        folded = Counter()
        for h, mass in masses.items():
            folded[h % modulus] += mass
        literal = Counter()
        for ell, (h, a), (other, b) in product(range(modulus), masses.items(), masses.items()):
            literal[(ell*(h-other)) % modulus] += a*b
        expected = modulus*sum(mass**2 for mass in folded.values())
        assert root_sum_remainder(literal,modulus) == root_sum_remainder({0: expected},modulus)
        cases += 1
    return cases


def primes_after(start, count):
    values = []
    candidate = start
    while len(values)<count:
        if all(candidate % n for n in range(2,isqrt(candidate)+1)):
            values.append(candidate)
        candidate+=1
    return values


def rectangle_family(prime, primes, shell, width, centre, eta):
    a,b = primes
    q = a*b
    stride = prime**(shell+1)
    low = 3*eta*q/width
    d1 = stride*a*ceil(low/(stride*a))
    d2 = stride*b*ceil(low/(stride*b))
    assert d1 <= 4*eta*q/width and d2 <= 4*eta*q/width
    offsets = ((0,1),(d1,-1),(d2,-1),(d1+d2,1))
    coefficients = Counter()
    base = []
    for m in range(ceil(centre*q),floor((centre+eta/width)*q)+1):
        if m % (stride//prime) or m % stride == 0:
            continue
        if any(gcd(m+offset,q)!=1 for offset,_ in offsets):
            continue
        base.append(m)
        for offset,sign in offsets:
            assert (m+offset) % stride == m % stride
            coefficients[m+offset] += sign
    assert base and max(map(abs,coefficients.values()))<=4
    for ell in primes:
        margins = Counter()
        for mode, weight in coefficients.items():
            margins[mode % ell] += weight
        assert not any(margins.values())
    assert all(gcd(mode,q)==1 for mode in coefficients)
    full_support = {mode for mode,weight in coefficients.items() if weight}
    assert full_support and max(full_support)<q/2
    assert max(full_support)<=q*(centre+9*eta/width)
    return q, tuple(base), d1, d2, full_support


def test_rectangle_coherence():
    factors = primes_after(6500,4)
    q_pairs = [(factors[0],factors[2]),(factors[1],factors[3])]
    eta = Fraction(1,100)
    width = 6
    centres = [Fraction(1,8), Fraction(1,8)+20*eta/width]
    total = 0
    min_cross = 1.0
    for p in [2,3]:
        models = {}
        for modulus_index, shell in product(range(2), range(2)):
            key = modulus_index,shell
            models[key] = rectangle_family(p,q_pairs[modulus_index],shell,width,centres[shell],eta)
        for modulus_index in range(2):
            q, _, _, _, support0 = models[(modulus_index,0)]
            _, _, _, _, support1 = models[(modulus_index,1)]
            assert max(support0)<min(support1)<q//2
        for d, first in product(range(width//2,width+1),range(2)):
            q0, base0, a0, b0, _ = models[(first,0)]
            q1, base1, a1, b1, _ = models[(1-first,1)]
            assert gcd(q0,q1)==1
            left_min = Fraction(d*(2*min(base0)+a0+b0),2*q0)
            left_max = Fraction(d*(2*max(base0)+a0+b0),2*q0)
            right_min = Fraction(d*(2*min(base1)+a1+b1),2*q1)
            right_max = Fraction(d*(2*max(base1)+a1+b1),2*q1)
            assert -Fraction(1,4)<left_min-right_max
            assert left_max-right_min<Fraction(1,4)
            left = sum(additive_phase(Fraction(m*d,q0)) for m in base0)/len(base0)
            right = sum(additive_phase(Fraction(m*d,q1)) for m in base1)/len(base1)
            left *= (1-additive_phase(Fraction(a0*d,q0)))*(1-additive_phase(Fraction(b0*d,q0)))
            right *= (1-additive_phase(Fraction(a1*d,q1)))*(1-additive_phase(Fraction(b1*d,q1)))
            cross = (left*right.conjugate()).real
            assert cross > 0
            min_cross = min(min_cross,cross)
            total += 1
    return total,min_cross


def test_budgets():
    h = Fraction(1,50)
    rho = Fraction(1,10)
    top_nearcase = 3 - 2*h - rho
    assert top_nearcase == Fraction(143,50)
    assert h - (3-h-top_nearcase) == -rho
    assert h - (h+rho) == -rho
    for delta in [Fraction(1,100),Fraction(1,10),Fraction(1,3)]:
        sharp_norm_square = h+4+2*(1-delta-h)
        assert sharp_norm_square - (6-h) == -2*delta
    return top_nearcase, -rho


if __name__ == "__main__":
    print("Gaussian Poisson packets and largest relative residual:", test_dual_poisson())
    print("exact folded Parseval replays:", test_exact_folding())
    print("strict distinct-shell coprime coherence and smallest real normalized cross:", test_rectangle_coherence())
    print("high-conductor near-diagonal exponent and relative saving:", test_budgets())

