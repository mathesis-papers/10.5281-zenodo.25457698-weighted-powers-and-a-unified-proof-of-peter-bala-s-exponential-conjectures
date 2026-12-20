"""Finite coefficient comparisons for four formal generating functions."""

from fractions import Fraction
from math import comb
from pathlib import Path
import argparse


def times(left, right, degree):
    product = [0] * (degree + 1)
    for i, a in enumerate(left[:degree + 1]):
        if a:
            for j, b in enumerate(right[:degree - i + 1]):
                if b:
                    product[i + j] += a * b
    return product


def exponential(slope, sign, parameter, degree):
    logarithm = [Fraction(0)] * (degree + 1)
    parameter_power = [1]
    for k in range(degree // slope + 1):
        for n in range(max(1, k), degree // slope + 1):
            weight = Fraction(sign ** n * comb(n, k) ** 2, n)
            shift = slope * n
            for j, coeff in enumerate(parameter_power[:degree - shift + 1]):
                if coeff:
                    logarithm[shift + j] += weight * coeff
        parameter_power = times(parameter_power, parameter, min(k + 1, degree))
    result = [Fraction(1)]
    for n in range(1, degree + 1):
        result.append(sum(k * logarithm[k] * result[n - k] for k in range(1, n + 1)) / n)
    return result


def normalized_root(polynomial, degree):
    root = [Fraction(1)]
    for n in range(1, degree + 1):
        value = polynomial[n] if n < len(polynomial) else 0
        root.append((Fraction(value) - sum(root[k] * root[n - k] for k in range(1, n))) / 2)
    return root


def radical(radical_input, numerator, shift, unit, degree):
    root = normalized_root(radical_input, degree + shift)
    difference = [(numerator[n] if n < len(numerator) else 0) - value
                  for n, value in enumerate(root)]
    assert not any(difference[:shift])
    result = []
    for n, value in enumerate(difference[shift:]):
        rest = sum(unit[k] * result[n - k] for k in range(1, min(n + 1, len(unit))))
        result.append((value - rest) / unit[0])
    return result


def checked_row(shift, offset, exponent_args, radical_args, degree):
    series = [0] * shift + exponential(*exponent_args, degree - shift)
    series[0] += offset
    assert series == radical(*radical_args, degree)
    assert all(term.denominator == 1 for term in series)
    return [int(term) for term in series]


def a119370_quadratic(degree):
    row = [1]
    for n in range(1, degree + 1):
        value = sum(row[k] * row[n - 1 - k] for k in range(n))
        if n >= 2:
            value += sum(row[k] * row[n - 2 - k] for k in range(n - 1)) - row[n - 2]
        row.append(value)
    return row


def check_powers():
    degree = 36
    for weight in (-2, 0, 1, 3):
        seq = [1]
        for n in range(1, degree + 1):
            square = times(seq, seq, n - 1)
            seq.append(square[-1] + (weight * (square[-2] - seq[-2]) if n >= 2 else 0))
        power = [1]
        for r in range(1, 7):
            power = times(power, seq, degree)
            for n in range(1, degree + 1):
                expected = sum(weight**k * comb(n-k-1, k) * comb(2*n-3*k+r, n-2*k)
                               * Fraction(r, 2*n-3*k+r) for k in range((n-1)//2 + 1))
                assert expected == power[n]
    print("Weighted formula agrees for weights -2, 0, 1, 3 and powers 1–6 in degrees 1–36.")




def main():
    check_powers()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bfile', type=Path, help='OEIS A119370 b-file for a separate comparison')
    args = parser.parse_args()
    degree = 100
    entries = {
        'A119370': (1, 1, (1, 1, [1, 1]), ([1, -4, -2, 0, 1], [1, 0, 1], 1, [2, 2])),
        'A167638': (3, 1, (2, 1, [1, 1]), ([1, 0, -4, -2, 0, 0, 1], [1, 2, 0, -1], 1, [2, 2])),
        'A129509': (3, 0, (1, -1, [0, 1]), ([1, 2, 3, -2, 1], [1, 1, 1], 0, [2])),
        'A105633': (0, 0, (1, 1, [1, -1]), ([1, -4, 2, 0, 1], [1, -2, 1], 2, [2, -2])),
    }
    rows = {name: checked_row(*entry, degree) for name, entry in entries.items()}
    fields = ('1 1 2 6 19 64 225 816', '1 0 0 1 0 2 1 5', '0 0 0 1 -1 0 2 -4', '1 2 4 9 22 57 154 429')
    assert len(rows) == len(fields)
    for (name, row), prefix in zip(rows.items(), fields):
        assert row[:8] == list(map(int, prefix.split()))
        print(f'{name}: exponential = radical in degrees 0–{degree}. The first eight terms match the entry.')
    assert rows['A119370'] == a119370_quadratic(degree)
    print(f'A119370: quadratic recurrence agrees in degrees 0–{degree}.')
    if args.bfile:
        with args.bfile.open(encoding='utf-8') as stream:
            terms = dict(tuple(map(int, line.split())) for raw in stream
                         if (line := raw.split('#', 1)[0].strip()))
        assert [terms[n] for n in range(degree + 1)] == rows['A119370']
        print(f'A119370: OEIS b-file agrees in degrees 0–{degree}.')


if __name__ == '__main__':
    main()
