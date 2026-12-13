import json
from itertools import combinations
from math import comb
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(state):
    length, prime = state['n'], state['q']
    order = length // 2
    constant, linear = state['modulus']
    matrix = state['A']
    require(state['format'] == 'hermitian' and linear == 0, 'unexpected format')
    require(all((val**2 + constant) % prime for val in range(prime)), 'reducible modulus')
    elements = range(prime**2)
    require(len(matrix) == order and all(len(row) == order for row in matrix), 'wrong dimensions')
    require(all(type(val) is int and val in elements for row in matrix for val in row), 'bad entry')

    def encode(real, imag):
        return real % prime + prime * (imag % prime)

    def multiply(left, right):
        imag, real = divmod(left, prime)
        ext, base = divmod(right, prime)
        return encode(real * base - constant * imag * ext, real * ext + imag * base)

    products = [[multiply(left, right) for right in elements] for left in elements]
    differences = [[encode(left % prime - right % prime, left // prime - right // prime)
                    for right in elements] for left in elements]
    inverses = [0] + [row.index(1) for row in products[1:]]
    conjugates = [encode(val % prime, -(val // prime)) for val in elements]
    generator = [[int(index == col) for col in range(order)] + row
                 for index, row in enumerate(matrix)]
    for first in generator:
        for second in generator:
            total = 0
            for left, right in zip(first, second):
                total = differences[total][products[left][conjugates[right]]]
            require(total == 0, 'nonzero Hermitian product')

    count = 0
    for subset in combinations(range(length), order):
        block = [[row[col] for col in subset] for row in generator]
        for col in range(order):
            pivot = next((row for row in range(col, order) if block[row][col]), None)
            if pivot is None:
                raise ValueError(f'singular restriction at {subset}')
            block[col], block[pivot] = block[pivot], block[col]
            lead = block[col]
            inverse = inverses[lead[col]]
            for row in block[col + 1:]:
                if row[col]:
                    multiples = products[products[row[col]][inverse]]
                    for pos in range(col + 1, order):
                        row[pos] = differences[row[pos]][multiples[lead[pos]]]
        count += 1
    require(count == comb(length, order), 'incomplete enumeration')
    print(f'AME({length},{prime}): {count} invertible restrictions')


if __name__ == '__main__':
    path = Path(__file__).parent / 'submission' / 'states.json'
    states = json.loads(path.read_text())['states']
    expected = [(10, 5), (12, 5), (14, 7), (18, 11), (18, 13)]
    require(sorted((state['n'], state['q']) for state in states) == expected, 'unexpected cells')
    for state in states:
        verify(state)
