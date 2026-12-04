"""Exact checks for local seam witnesses, digital increments, and shared lag classes."""

from fractions import Fraction
from itertools import product
from math import comb, gcd


def digits(number, base, width):
    result = []
    for _ in range(width):
        number, digit = divmod(number, base)
        result.append(digit)
    return tuple(result)


def local_value(number, base, length, table):
    width = len(next(iter(table)))
    word = digits(number, base, length)
    return sum(table[word[start : start + width]] for start in range(length - width + 1))


def seam_table(base, lag, modulus, coefficients):
    return {
        word: sum(coefficients[j - 1] * word[0] * word[j] for j in range(1, lag + 1)) % modulus
        for word in product(range(base), repeat=lag + 1)
    }


def reduce_memory(base, modulus, table):
    width = len(next(iter(table)))
    while width > 1:
        for middle in product(range(base), repeat=width - 2):
            for left in range(base - 1):
                for right in range(base - 1):
                    delta = (
                        table[(left + 1, *middle, right + 1)] - table[(left + 1, *middle, right)]
                        - table[(left, *middle, right + 1)] + table[(left, *middle, right)]
                    ) % modulus
                    if delta:
                        return table, (left, middle, right, delta)
        shorter = {}
        for word in product(range(base), repeat=width - 1):
            shorter[word] = (table[(*word, 0)] + table[(0, *word)] - table[(0, *word[:-1], 0)]) % modulus
        table = shorter
        width -= 1
    constant = table[(0,)]
    return {word: (value - constant) % modulus for word, value in table.items()}, None


def integer_additive(base, modulus, table):
    slope = table[(1,)]
    return (base - 1) * slope % modulus == 0 and all(
        (table[(digit,)] - digit * slope) % modulus == 0 for digit in range(base)
    )


def choose_cut(base, minimum, memory, shift):
    if shift % base ** (minimum + memory) == 0:
        return minimum, True
    power = 0
    while shift % base ** (power + 1) == 0:
        power += 1
    return max(minimum, power + 2), False


def unaligned_seam(base, modulus, shift, left, right, minimum):
    left, left_witness = reduce_memory(base, modulus, left)
    right, right_witness = reduce_memory(base, modulus, right)
    memory = max(len(next(iter(left))), len(next(iter(right)))) - 1
    if not memory:
        return False
    cut, aligned = choose_cut(base, minimum, memory, shift)
    if aligned:
        return False
    block = base**cut
    top_place = block // base
    upper_shift, low_shift = divmod(shift, block)
    assert low_shift % top_place
    step_high = base ** (memory - 1)
    use_left = len(next(iter(left))) == memory + 1
    lower_digit, middle, high_digit, delta = left_witness if use_left else right_witness
    jump = (lower_digit + 1) * top_place
    if not use_left:
        jump = (jump - low_shift) % block
    assert 0 < jump < block
    carry = int(jump + low_shift >= block)
    assert carry == int(jump - 1 + low_shift >= block)

    chosen_upper = sum(digit * base**idx for idx, digit in enumerate((*middle, high_digit)))
    if not use_left:
        chosen_upper = (chosen_upper - upper_shift - carry) % (base**memory)
    length = cut + minimum + 3 * memory + 8
    first = chosen_upper * block + jump - 1
    step = step_high * block

    def phase(number):
        return local_value(number, base, length, left) + local_value(number + shift, base, length, right)

    assert (phase(first + 1 + step) - phase(first + 1) - phase(first + step) + phase(first)) % modulus == delta
    return True


def check_all_binary_memory_one_pairs():
    words = tuple(product(range(2), repeat=2))
    functions = [dict(zip(words, values)) for values in product(range(2), repeat=4)]
    phases = 0
    seams = 0
    for left, right in product(functions, repeat=2):
        combined = {word: (left[word] + right[word]) % 2 for word in words}
        reduced, witness = reduce_memory(2, 2, combined)
        resonant = witness is None and integer_additive(2, 2, reduced)
        if resonant:
            for high, low in product(range(2), repeat=2):
                values = {
                    local_value((high << 5) | (middle << 1) | low, 2, 6, combined) % 2
                    for middle in range(16)
                }
                assert len(values) == 1
            phases += 1
        for shift in range(1, 41):
            seams += unaligned_seam(2, 2, shift, left, right, 4)
    return phases, seams


def check_quadratic_seams():
    checks = 0
    for base, modulus in ((2, 7), (3, 8), (4, 9), (5, 6)):
        left = seam_table(base, 4, modulus, (0, 1, 0, 2))
        right = seam_table(base, 3, modulus, (1, 0, 2))
        for shift in list(range(1, 24)) + [base**j for j in range(2, 11)]:
            checks += unaligned_seam(base, modulus, shift, left, right, 6)
            checks += unaligned_seam(base, modulus, shift, right, left, 6)
        cut = 6
        block = base**cut
        for highest_surviving in (1, 2, 3, 4):
            coeffs1 = (1, 2, 1, 2)
            coeffs2 = tuple(-value + int(index + 1 == highest_surviving) for index, value in enumerate(coeffs1))
            phase1 = seam_table(base, 4, modulus, coeffs1)
            phase2 = seam_table(base, 4, modulus, coeffs2)
            step = block * base ** (highest_surviving - 1)
            point = block // base - 1
            for shift in (0, base ** (cut + 4), 3 * base ** (cut + 4)):
                def phase(number):
                    return local_value(number, base, 15, phase1) + local_value(number + shift, base, 15, phase2)

                assert (phase(point + 1 + step) - phase(point + 1) - phase(point + step) + phase(point)) % modulus == 1
                checks += 1
    return checks


def check_digit_gradient():
    cases = 0
    for base, modulus, step in ((2, 4, 7), (3, 5, 4), (4, 3, 5), (5, 4, 3)):
        assert gcd(step, base) == 1
        for values in product(range(modulus), repeat=base - 1):
            digit_value = (0, *values)
            table = {(digit,): value for digit, value in enumerate(digit_value)}
            limit = base**4
            summed = [sum(digit_value[digit] for digit in digits(n, base, 8)) % modulus for n in range(limit + step + 1)]
            gradient = [(a - b) % modulus for a, b in zip(summed[1:], summed)]
            found = any(gradient[n + step] != gradient[n] for n in range(limit))
            assert found != integer_additive(base, modulus, table)
            cases += 1
    return cases


def check_torsion_steps():
    cases = 0
    for base in range(2, 10):
        for order in range(2, 31):
            for degree in range(2, 7):
                rest = order
                coprime_factor = 1
                for prime in range(2, order + 1):
                    if rest % prime:
                        continue
                    power = 1
                    while rest % prime == 0:
                        rest //= prime
                        power *= prime
                    if base % prime:
                        extra = 1
                        while extra * prime <= degree - 1:
                            extra *= prime
                        coprime_factor *= power * extra
                for memory in (1, 2, 4):
                    upper_modulus = base**memory
                    inverse = pow(coprime_factor, -1, upper_modulus)
                    for residue in {0, base ** (memory - 1), (base - 1) * base ** (memory - 1)}:
                        multiplier = (residue * inverse) % upper_modulus or upper_modulus
                        upper_step = multiplier * coprime_factor
                        step = upper_step * base**10
                        assert upper_step % upper_modulus == residue
                        assert all(comb(step, j) % order == 0 for j in range(1, degree))
                        cases += 1
    return cases


def check_shared_lag_kernel():
    cases = 0
    for base in range(2, 8):
        for moduli in product(range(1, 8), repeat=3):
            predicted = all(gcd(modulus, 2 * (base - 1)) == 1 for modulus in moduli) and all(
                gcd(moduli[i], moduli[j]) == 1 for i in range(3) for j in range(i)
            )
            kernel_free = not any(
                any(indices) and (2 * (base - 1) ** 2 * sum(Fraction(i, m) for i, m in zip(indices, moduli))).denominator == 1
                for indices in product(*(range(modulus) for modulus in moduli))
            )
            assert predicted == kernel_free
            cases += 1
    return cases


def lag_difference(number, length):
    word = digits(number, 2, length)
    return sum(a * b for a, b in zip(word, word[2:])) - sum(a * b for a, b in zip(word, word[1:]))


def check_power_of_two_obstruction():
    cases = 0
    for length in range(5, 15):
        target = 1 << length
        for number in range(1, target, 2):
            x = digits(number - 1, 2, length)
            delta = lag_difference(target - number, length) - lag_difference(number, length)
            assert delta == 2 * x[1] - x[2] + x[-2] - 1
            assert -2 <= delta <= 2 and delta % 7 != 3
            cases += 1
        assert lag_difference(target - 2, length) == -1
    return cases


if __name__ == '__main__':
    phases, seams = check_all_binary_memory_one_pairs()
    print(f'Binary one-step phases: {phases} resonant pairs and {seams} unaligned seam checks.')
    print(f'Quadratic multi-lag seams: {check_quadratic_seams()} cases.')
    print(f'Digit-additive gradient: {check_digit_gradient()} tables.')
    print(f'CRT seam and binomial divisibility: {check_torsion_steps()} choices.')
    print(f'Shared-lag kernels: {check_shared_lag_kernel()} choices.')
    print(f'Power-of-two obstruction: {check_power_of_two_obstruction()} odd splits and 10 even cases.')
