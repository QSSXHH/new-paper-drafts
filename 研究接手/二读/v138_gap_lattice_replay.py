"""Finite integer certificates for selected real-phase witness lattices."""
from itertools import product
from math import comb


def block_counts(word, depth, incoming, memory):
    if memory == 0:
        ones = word.bit_count()
        return (depth - ones, ones)
    counts = [0, 0, 0, 0]
    previous = incoming
    for position in range(depth):
        digit = (word >> position) & 1
        counts[2*previous + digit] += 1
        previous = digit
    return tuple(counts)


def local_rows(depth, order, memory):
    size = 1 << depth
    coefficients = [(-1)**(order-j)*comb(order,j) for j in range(order+1)]
    rows = {}
    for incoming in range(1 << memory):
        counts = [block_counts(w,depth,incoming,memory) for w in range(size)]
        for shift in range(size):
            tests = []
            for n in range(size-order):
                start = n + shift
                if start//(size//2) != (start+order)//(size//2):
                    tests.append(None)
                    continue
                words = [counts[(start+j)%size] for j in range(order+1)]
                tests.append(tuple(sum(c*v for c,v in zip(coefficients,col)) for col in zip(*words)))
            rows[incoming,shift] = tests
    return rows


def echelon(rows, width):
    """Integer row operations that leave the generated lattice unchanged."""
    basis = []
    active = [list(row) for row in set(rows) if any(row)]
    for column in range(width):
        nonzero = next((i for i,row in enumerate(active) if row[column]),None)
        if nonzero is None:
            continue
        row = active.pop(nonzero)
        for i,other in enumerate(active):
            while other[column]:
                quotient = row[column]//other[column]
                row,other = other,[a-quotient*b for a,b in zip(row,other)]
            active[i] = other
        if row[column] < 0:
            row = [-value for value in row]
        basis.append((column,row))
    return basis


def contains(target, basis):
    current = list(target)
    for column,row in basis:
        quotient,remainder = divmod(current[column],row[column])
        if remainder:
            return False
        current = [a-quotient*b for a,b in zip(current,row)]
    return not any(current)


def coverage(depth, order, memory):
    size = 1 << depth
    cached = local_rows(depth,order,memory)
    targets = [(-1,1)] if memory == 0 else [(1,-1,-1,1),(-2,1,1,0)]
    tested = 0
    # Interchanging tracks exchanges the two halves of every vector.
    keys = sorted(cached)
    for i,left in enumerate(keys):
        for right in keys[i:]:
            tests = [a+b for a,b in zip(cached[left],cached[right])
                     if a is not None and b is not None]
            basis = echelon(tests,2*len(targets[0]))
            if not all(contains(target+target,basis) for target in targets):
                return False,tested,left,right
            tested += 1
    return True,tested,None,None


def verify_embedding(depth, order, memory):
    low = local_rows(depth,order,memory)
    high = local_rows(depth+1,order,memory)
    bound = 1 << depth
    tests = 0
    for key,rows in low.items():
        incoming,shift = key
        for n,val in enumerate(rows):
            if val is None:
                continue
            assert high[incoming,shift][n] == high[incoming,shift+bound][n] == val
            tests += 2
    return tests


def run():
    for memory,order in product((0,1),(2,3)):
        for depth in range(2,9):
            complete,tested,left,right = coverage(depth,order,memory)
            if complete:
                print(f"q=2 tracks=2 memory={memory} order={order}: "
                      f"first length {depth}, {tested} incoming/offset pairs, "
                      f"{verify_embedding(depth,order,memory)} extension identities")
                break
        else:
            raise AssertionError((memory,order,left,right))


if __name__ == "__main__":
    run()

