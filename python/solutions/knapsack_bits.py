def lattice_basis(weights, target):
    """Basis (2.4): row i is (0, ..., 1, ..., 0, -a_i), and the last row is (0, ..., 0, target)."""
    n = len(weights)
    rows = []
    for i, weight in enumerate(weights):
        row = [0] * (n + 1)
        row[i] = 1
        row[n] = -weight
        rows.append(row)
    rows.append([0] * n + [target])
    return rows


def read_bits(row, n):
    """A row gives bits when only one number other than 0, such as 1 or -1, is among its first n numbers."""
    values = {value for value in row[:n] if value != 0}
    if len(values) != 1:
        return None
    return [0 if value == 0 else 1 for value in row[:n]]


def recover(oracle) -> list[int]:
    info = oracle.info()
    weights, M = info["weights"], info["ciphertext"]
    n = len(weights)

    # Add the rows whose message bit is 1, then the last row. The result is
    # (x_1, ..., x_n, M - sum of x_i * a_i) = (x_1, ..., x_n, 0): a lattice vector made of 0 and 1.
    # It is much shorter than the rows we start with, and LLL makes the rows short,
    # so this vector almost always appears as one of the reduced rows.
    # Pass 2 does the same with sum(a) - M, the ciphertext of the flipped message.
    for target, flipped in ((M, False), (sum(weights) - M, True)):
        reduced = oracle.reduce(lattice_basis(weights, target))
        for row in reduced:
            bits = read_bits(row, n)
            if bits is None:
                continue
            if flipped:
                bits = [1 - bit for bit in bits]
            # Keep only bits that really encrypt to M.
            if sum(weight for weight, bit in zip(weights, bits) if bit == 1) == M:
                return bits
    return [0] * n  # no row gave the message
