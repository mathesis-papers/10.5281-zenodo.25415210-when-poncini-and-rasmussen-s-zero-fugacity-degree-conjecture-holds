"""Exact minimal-polynomial certificates for the zero-fugacity Hamiltonian."""
import argparse
import json
from functools import cache
from itertools import islice
from math import isqrt
from pathlib import Path


@cache
def matchings(size):
    if size == 0:
        return ((),)
    result = []
    for partner in range(1, size, 2):
        for inside in matchings(partner - 1):
            for outside in matchings(size - partner - 1):
                result.append((partner, *(x + 1 for x in inside), 0,
                               *(x + partner + 1 for x in outside)))
    return tuple(result)


def diagram_action(width):
    diagrams = matchings(2 * width)
    index = {diagram: i for i, diagram in enumerate(diagrams)}
    identity = index[tuple(reversed(range(2 * width)))]
    columns = []
    for diagram in diagrams:
        column = []
        for left in range(width - 1):
            right = left + 1
            first, second = diagram[left], diagram[right]
            if first == right:
                continue
            joined = list(diagram)
            joined[left], joined[right] = right, left
            joined[first], joined[second] = second, first
            column.append(index[tuple(joined)])
        columns.append(column)
    return columns, identity


def step(columns, vector):
    result = [0] * len(columns)
    for destinations, coefficient in zip(columns, vector):
        if coefficient:
            for destination in destinations:
                result[destination] -= coefficient
    return result


def horner(columns, identity, coefficients):
    vector = [0] * len(columns)
    for coefficient in reversed(coefficients):
        vector = step(columns, vector)
        vector[identity] += coefficient
    return vector


def relation(columns, identity, prime, max_degree):
    power = [0] * len(columns)
    power[identity] = 1
    rows, pivots = [], []
    for exponent in range(max_degree + 1):
        vector = power[:]
        coeffs = [0] * exponent + [1]
        for pivot, row, history in rows:
            multiplier = vector[pivot]
            if multiplier:
                vector = [(x - multiplier*y) % prime for x, y in zip(vector, row)]
                for index, item in enumerate(history):
                    coeffs[index] = (coeffs[index] - multiplier*item) % prime
        pivot = next((i for i, x in enumerate(vector) if x), None)
        if pivot is None:
            return coeffs, pivots
        inverse = pow(vector[pivot], -1, prime)
        pivots.append(pivot)
        rows.append((pivot, [(inverse*x) % prime for x in vector],
                     [(inverse*x) % prime for x in coeffs]))
        if exponent < max_degree:
            power = [x % prime for x in step(columns, power)]
    raise ValueError('degree cap below first modular dependence')


def is_prime(value):
    return value >= 2 and all(value % i for i in range(2, isqrt(value) + 1))


def discover(width, columns, identity):
    cap = min(len(columns), (3**((width+1)//2) + (-1)**width*3**((width-1)//2))//2)
    primes = (i for i in range(1000003, 1000500, 2) if is_prime(i))
    modulus, lifted, best_prime = 1, [], None
    for prime in islice(primes, 12):
        coeffs, pivots = relation(columns, identity, prime, cap)
        if len(coeffs) < len(lifted):
            continue
        if len(coeffs) > len(lifted):
            modulus, lifted, best_prime = 1, [0] * len(coeffs), prime
        inverse = pow(modulus, -1, prime)
        lifted = [x + modulus*((y-x)*inverse % prime) for x,y in zip(lifted,coeffs)]
        modulus *= prime
        centered = [x if 2*x <= modulus else x-modulus for x in lifted]
        if not any(horner(columns, identity, centered)):
            return {'width': width, 'prime': best_prime, 'coefficients': centered}
    raise ValueError(f'no integer certificate at width {width}')


def check(item, columns, identity):
    width, prime, coeffs = item['width'], item['prime'], item['coefficients']
    degree = len(coeffs) - 1
    if not is_prime(prime) or coeffs[-1] != 1:
        raise ValueError(f'invalid prime or leading coefficient at width {width}')
    if any(horner(columns, identity, coeffs)):
        raise ValueError(f'nonzero integer Horner remainder at width {width}')
    found, pivots = relation(columns, identity, prime, degree)
    if len(pivots) != degree or found != [x % prime for x in coeffs]:
        raise ValueError(f'wrong modular rank or relation at width {width}')
    print(f'n={width}: {len(columns)} diagrams, integer annihilator degree {degree}, '
          f'rank of first {degree} powers modulo {prime} = {len(pivots)}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--discover', type=int, nargs='+', metavar='WIDTH')
    args = parser.parse_args()
    file = Path(__file__).with_name('certificates.json')
    if args.discover:
        items = []
        for width in args.discover:
            columns, identity = diagram_action(width)
            item = discover(width, columns, identity)
            check(item, columns, identity)
            items.append(item)
        file.write_text(json.dumps(items, indent=2)+'\n')
    else:
        for item in json.loads(file.read_text()):
            check(item, *diagram_action(item['width']))


if __name__ == '__main__':
    main()
