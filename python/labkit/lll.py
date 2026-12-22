"""This lab's LLL reduction, written again in Python for the take-home kit.

For this classroom game only. It repeats, step by step, the textbook LLL of the page
(src/lll.ts): size-reduce row k against rows k-1 down to 0, then the Lovasz test with the
constant delta, then a swap or the next row. Like the page, it computes the Gram-Schmidt
values in floating point, rounds exactly as JavaScript's Math.round does, and checks the
result afterwards in exact integer arithmetic. So the kit returns the same reduced basis as
the page. Do not use it for anything else: real work needs a maintained library.
"""

import math

MAX_ROUNDS = 20_000
SAFE = 2**53 - 1


class ReductionError(ValueError):
    """The basis cannot be reduced, or the result cannot be confirmed."""


def _dot(a, b):
    total = 0.0
    for x, y in zip(a, b):
        total += x * y
    return total


def _round(x):
    """JavaScript's Math.round: the nearest whole number, halves rounded up."""
    low = math.floor(x)
    return low + 1 if x - low >= 0.5 else low


def _gram_schmidt_row(row, gso):
    """The Gram-Schmidt vector of one row against the earlier vectors, and its mu values."""
    vector = list(row)
    mu = []
    for earlier in gso:
        size = _dot(earlier, earlier)
        if size == 0:
            mu.append(0.0)
            continue
        coefficient = _dot(row, earlier) / size
        mu.append(coefficient)
        vector = [v - e * coefficient for v, e in zip(vector, earlier)]
    return vector, mu


def _rank(rows):
    """Row rank by elimination with the largest pivot, with the page's tolerance of 1e-12."""
    matrix = [list(row) for row in rows]
    count, width = len(matrix), len(matrix[0])
    rank = 0
    for column in range(width):
        if rank >= count:
            break
        pivot = rank
        for row in range(rank + 1, count):
            if abs(matrix[row][column]) > abs(matrix[pivot][column]):
                pivot = row
        if abs(matrix[pivot][column]) < 1e-12:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        value = matrix[rank][column]
        for row in range(rank + 1, count):
            factor = matrix[row][column] / value
            for c in range(column, width):
                matrix[row][c] -= factor * matrix[rank][c]
        rank += 1
    return rank


def _determinant(matrix):
    """Exact determinant of an integer matrix (fraction-free elimination)."""
    work = [list(row) for row in matrix]
    size, sign, previous = len(work), 1, 1
    for k in range(size - 1):
        pivot = next((row for row in range(k, size) if work[row][k] != 0), None)
        if pivot is None:
            return 0
        if pivot != k:
            work[k], work[pivot] = work[pivot], work[k]
            sign = -sign
        for i in range(k + 1, size):
            for j in range(k + 1, size):
                work[i][j] = (work[i][j] * work[k][k] - work[i][k] * work[k][j]) // previous
            work[i][k] = 0
        previous = work[k][k]
    return sign * work[size - 1][size - 1]


def _whole(matrix):
    """The matrix as Python integers, or None when a value is not a whole number below 2^53."""
    out = []
    for row in matrix:
        values = []
        for value in row:
            if not math.isfinite(value) or value != int(value) or abs(value) > SAFE:
                return None
            values.append(int(value))
        out.append(values)
    return out


def reduce(basis, delta):
    """Return the LLL-reduced basis, or raise ReductionError as the page would refuse it."""
    rows = [[float(value) for value in row] for row in basis]
    count = len(rows)
    if _rank(rows) < count:
        raise ReductionError("dependent")
    transform = [[float(i == j) for j in range(count)] for i in range(count)]
    k, rounds = 1, 0
    while k < count:
        rounds += 1
        if rounds > MAX_ROUNDS:
            raise ReductionError("rounds")
        # Rows 0 .. k-1 do not change while row k is size-reduced, so their vectors stay valid.
        gso = []
        for row in rows[:k]:
            gso.append(_gram_schmidt_row(row, gso)[0])
        for j in range(k - 1, -1, -1):
            size = _dot(gso[j], gso[j])
            c = _round(_dot(rows[k], gso[j]) / size) if size != 0 else 0
            if c == 0:
                continue
            c = float(c)
            rows[k] = [x - c * y for x, y in zip(rows[k], rows[j])]
            transform[k] = [x - c * y for x, y in zip(transform[k], transform[j])]
        current, mu = _gram_schmidt_row(rows[k], gso)
        left = delta * _dot(gso[k - 1], gso[k - 1])
        moved = [a + b * mu[k - 1] for a, b in zip(current, gso[k - 1])]
        if left <= _dot(moved, moved) + 1e-12:
            k += 1
        else:
            rows[k - 1], rows[k] = rows[k], rows[k - 1]
            transform[k - 1], transform[k] = transform[k], transform[k - 1]
            k = max(k - 1, 1)
    reduced, unimodular = _whole(rows), _whole(transform)
    original = [[int(value) for value in row] for row in basis]
    if reduced is None or unimodular is None or _determinant(unimodular) not in (1, -1):
        raise ReductionError("inexact")
    for row, coefficients in zip(reduced, unimodular):
        for column in range(count):
            if row[column] != sum(c * original[j][column] for j, c in enumerate(coefficients)):
                raise ReductionError("inexact")
    return reduced
