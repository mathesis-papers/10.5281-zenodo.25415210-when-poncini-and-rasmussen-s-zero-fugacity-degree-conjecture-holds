"""Count distinct signed cosine sums using exact cyclotomic arithmetic."""
from functools import lru_cache


def quotient(dividend, divisor):
    remainder = list(dividend)
    result = [0] * (len(remainder) - len(divisor) + 1)
    for shift in reversed(range(len(result))):
        coefficient = remainder[shift + len(divisor) - 1]
        result[shift] = coefficient
        for index, value in enumerate(divisor):
            remainder[shift + index] -= coefficient * value
    assert not any(remainder)
    return tuple(result)


@lru_cache(None)
def cyclotomic(order):
    polynomial = (-1,) + (0,) * (order - 1) + (1,)
    for divisor in range(1, order):
        if order % divisor == 0:
            polynomial = quotient(polynomial, cyclotomic(divisor))
    return polynomial


def powers(order):
    polynomial = cyclotomic(order)
    degree = len(polynomial) - 1
    result = [(1,) + (0,) * (degree - 1)]
    for exponent in range(1, order):
        last = result[-1]
        result.append(tuple((last[index - 1] if index else 0) - last[-1] * polynomial[index]
                            for index in range(degree)))
    return result


def spectral_degree(width):
    residues = powers(2 * width)
    sums = {tuple(0 for _ in residues[0])}
    for index in range(1, (width - 1) // 2 + 1):
        cosine = tuple(left + right for left, right in zip(residues[index], residues[-index]))
        sums = {tuple(value + sign * increment for value, increment in zip(vector, cosine))
                for vector in sums for sign in (-1, 0, 1)}
    return len(sums) * (1 if width % 2 else 2)


if __name__ == '__main__':
    expected = [2, 3, 6, 9, 18, 27, 54, 57, 162]
    for width in range(2, 19):
        degree = spectral_degree(width)
        predicted = (1 if width % 2 else 2) * 3 ** ((width - 1) // 2)
        if width <= 10:
            assert degree == expected[width - 2]
        if width in (9, 12, 15, 18):
            assert degree < predicted
        else:
            assert degree == predicted
        print(f'n={width}: degree {degree}, conjectured {predicted}')
