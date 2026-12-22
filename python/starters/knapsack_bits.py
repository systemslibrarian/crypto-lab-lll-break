def encrypt(bits, weights) -> int:
    """The ciphertext of a message: the sum of the weights whose bit is 1."""
    return sum(weight for bit, weight in zip(bits, weights) if bit == 1)


def show(rows) -> None:
    """Print a basis, one row per line."""
    for row in rows:
        print("  ", row)


def recover(oracle) -> list[int]:
    info = oracle.info()
    weights, M = info["weights"], info["ciphertext"]
    n = len(weights)
    print("public weights a:", weights)
    print("ciphertext M:", M)

    # oracle.reduce(basis) runs this lab's LLL on a square list of rows and returns the
    # reduced rows, for example: show(oracle.reduce([[1, 0, -5], [0, 1, -7], [0, 0, 12]]))
    # You may call it at most twice in one game.

    # TODO: build basis (2.4) for these weights and M, reduce it, and read the message
    # bits out of a reduced row. Check your bits with encrypt() before you return them.
    bits = [0] * n
    print("encrypt(bits) =", encrypt(bits, weights))
    return bits
