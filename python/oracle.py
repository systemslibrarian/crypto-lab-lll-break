"""The LLL Break game: read the message bits of a toy Merkle-Hellman ciphertext out of a
reduced lattice basis, using public data alone.

Every game makes a new key with 10 public weights and encrypts a new random message of 10
bits. Your program gets the public weights and the ciphertext M. It may hand a basis to
oracle.reduce, which runs the LLL reduction of this lab. You win when your bits encrypt to M
and they come out of a row that oracle.reduce returned for basis (2.4) of this game.

This file is a separate Python version of the game on the page. It uses only the Python
standard library and labkit/lll.py, the kit's copy of the page's LLL.
"""

import math
import secrets
from collections import namedtuple

from labkit import lll

EXERCISES = ("knapsack-bits",)
WEIGHTS = 10
SCALE_BITS = 6
INFO_LIMIT = 8
REDUCE_LIMIT = 2
MAX_ROWS = WEIGHTS + 1
DELTA = 0.99
SCREEN = 2**53 - 1

Key = namedtuple("Key", "private_weights modulus multiplier public_weights")
Round = namedtuple("Round", "key bits ciphertext")
Result = namedtuple("Result", "won title detail")
Evaluation = namedtuple("Evaluation", "reduced_the_basis reencrypts from_reduced_basis won total target row")

SHAPE = f"a list of {WEIGHTS} bits, each 0 or 1, for example [0, 1, 1, 0, 1, 0, 0, 1, 0, 1]"
BASIS_EXAMPLE = "for example [[1, 0, -5], [0, 1, -7], [0, 0, 12]]"


def make_key(private_weights, modulus, multiplier):
    """The public weights a_i = w * a'_i mod m of a Merkle-Hellman key."""
    return Key(list(private_weights), modulus, multiplier, [multiplier * a % modulus for a in private_weights])


def generate_key(n=WEIGHTS, scale_bits=SCALE_BITS, below=secrets.randbelow):
    """A new key, drawn as in Exhibit 6.

    a'_i is uniform from (2^(i-1) - 1) * 2^k + 1 to 2^(i-1) * 2^k, so every weight is larger than
    all earlier ones together (superincreasing). m is uniform from sum(a') + 1 to 2 * sum(a'),
    and w is uniform from 2 to m - 2, drawn again until it has an inverse modulo m.
    """
    scale = 2**scale_bits
    private = []
    for i in range(1, n + 1):
        low, high = (2 ** (i - 1) - 1) * scale + 1, 2 ** (i - 1) * scale
        private.append(low + below(high - low + 1))
    total = sum(private)
    modulus = total + 1 + below(total)
    while True:
        multiplier = 2 + below(modulus - 3)
        if math.gcd(multiplier, modulus) == 1:
            return make_key(private, modulus, multiplier)


def encrypt(weights, bits):
    """The ciphertext: the sum of the weights whose bit is 1."""
    return sum(weight for weight, bit in zip(weights, bits) if bit == 1)


def draw_round(below=secrets.randbelow):
    """A new key and a new message, not all 0 and not all 1."""
    key = generate_key(below=below)
    while True:
        bits = [below(2) for _ in range(WEIGHTS)]
        if any(bits) and not all(bits):
            return Round(key, bits, encrypt(key.public_weights, bits))


def lattice_basis(weights, target):
    """Basis (2.4) of Lagarias and Odlyzko: rows (0, .., 1, .., 0, -a_i), then (0, ..., 0, target)."""
    n = len(weights)
    rows = [[1 if j == i else 0 for j in range(n)] + [-weight] for i, weight in enumerate(weights)]
    return rows + [[0] * n + [target]]


def game_bases(game_round):
    """Basis (2.4) of this game for M and for sum(a) - M, in the order of the two passes."""
    weights, M = game_round.key.public_weights, game_round.ciphertext
    return [("M", lattice_basis(weights, M)), ("sum(a) - M", lattice_basis(weights, sum(weights) - M))]


def read_row(row, n=WEIGHTS):
    """The bits of a row with only one number other than 0 among its first n numbers, else None."""
    value = 0
    for number in row[:n]:
        if number == 0:
            continue
        if value == 0:
            value = number
        elif number != value:
            return None
    if value == 0:
        return None
    return [0 if number == 0 else 1 for number in row[:n]]


def evaluate(bits, game_round, reductions):
    """Each win condition on its own. `reductions` holds (basis, reduced basis) for every oracle.reduce call."""
    weights, M = game_round.key.public_weights, game_round.ciphertext
    total = encrypt(weights, bits)
    reduced_the_basis, target, row = False, None, None
    for basis, reduced in reductions:
        for name, own in game_bases(game_round):
            if basis != own:
                continue
            reduced_the_basis = True
            if row is not None:
                continue
            for index, reduced_row in enumerate(reduced):
                read = read_row(reduced_row)
                if read is not None and (read if name == "M" else [1 - bit for bit in read]) == bits:
                    target, row = name, index
                    break
    reencrypts = total == M
    from_reduced_basis = row is not None
    return Evaluation(reduced_the_basis, reencrypts, from_reduced_basis, reencrypts and from_reduced_basis, total, target, row)


def first_difference(reductions, game_round):
    """Where the program's basis differs from basis (2.4) for M, in the first call with the right number of rows."""
    own = game_bases(game_round)[0][1]
    call = next((index for index, (basis, _) in enumerate(reductions) if len(basis) == len(own)), 0)
    basis = reductions[call][0]
    if len(basis) != len(own):
        return f"Call {call + 1} of oracle.reduce sent {len(basis)} rows, but basis (2.4) for {WEIGHTS} weights has {len(own)}."
    for r, (mine, printed) in enumerate(zip(basis, own)):
        for c, (value, wanted) in enumerate(zip(mine, printed)):
            if value != wanted:
                return f"In call {call + 1} of oracle.reduce, row {r + 1}, number {c + 1} is {value}, but basis (2.4) has {wanted} there."
    return "That basis is basis (2.4)."


def explain(result, game_round, reductions):
    """The title and the detail, naming the first thing that went wrong."""
    M = game_round.ciphertext
    if not result.from_reduced_basis and not result.reduced_the_basis:
        if not reductions:
            detail = (
                "Your program did not call oracle.reduce. Build basis (2.4) from the public weights and M, and "
                "reduce it. This game counts only bits that a row of the reduced basis gives, because it measures the lattice attack."
            )
        else:
            detail = (
                "No call to oracle.reduce used basis (2.4) of this game, for M or for sum(a) - M. "
                f"{first_difference(reductions, game_round)} "
                "This game needs exactly basis (2.4), with the same signs and the same order of rows."
            )
        return Result(False, "This game's basis was never reduced", detail)
    if not result.reencrypts:
        return Result(
            False,
            "These bits do not encrypt to the ciphertext",
            f"The weights where your bits are 1 add up to {result.total}, but the ciphertext M is {M}.",
        )
    if not result.from_reduced_basis:
        return Result(
            False,
            "These bits did not come out of the reduced basis",
            "They encrypt to M, but no row that oracle.reduce returned for basis (2.4) of this game gives them. "
            f"A row gives bits when only one number other than 0 appears among its first {WEIGHTS} numbers: "
            "then 0 means bit 0, and the other number means bit 1. "
            "For the basis with sum(a) - M, flip every bit.",
        )
    if result.target == "M":
        where = f"Row {result.row + 1} of the reduced basis for M gives these bits"
    else:
        where = f"Row {result.row + 1} of the reduced basis for sum(a) - M gives these bits after every bit is flipped"
    return Result(
        True,
        "Message bits recovered from public data alone",
        f"{where}, and they encrypt to M = {M}. This key encrypts no other message of {WEIGHTS} bits to M, "
        "so these are the bits that were sent.",
    )


def _number(value):
    """A whole number as the page sees it (2.0 arrives as 2), or None."""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    if isinstance(value, float) and not value.is_integer():
        return None
    if abs(value) > SCREEN:
        return None
    return int(value)


def read_bits(raw):
    """Check the shape of the answer. A wrong shape ends the game as an error, never as a loss."""
    if isinstance(raw, str):
        raise TypeError(
            f'recover(oracle) must return {SHAPE}, not text. To turn text such as "0110100101" into a list, '
            "write [int(c) for c in text]."
        )
    if not isinstance(raw, (list, tuple)):
        raise TypeError(f"recover(oracle) must return {SHAPE}.")
    if len(raw) != WEIGHTS:
        raise ValueError(f"recover(oracle) must return {SHAPE}. Your list has {len(raw)} items.")
    bits = []
    for index, value in enumerate(raw):
        number = _number(value)
        if number not in (0, 1):
            raise ValueError(f"recover(oracle) must return {SHAPE}. The item at index {index} is not 0 or 1.")
        bits.append(number)
    return bits


def read_basis(raw):
    """Check a basis for oracle.reduce. Every refusal ends the game as an error."""
    if not isinstance(raw, (list, tuple)) or not all(isinstance(row, (list, tuple)) for row in raw):
        raise TypeError(f"oracle.reduce(basis) needs a basis: a list of rows, each a list of whole numbers, {BASIS_EXAMPLE}.")
    if not 2 <= len(raw) <= MAX_ROWS:
        raise ValueError(f"oracle.reduce takes from 2 to {MAX_ROWS} rows, but your basis has {len(raw)}.")
    basis, largest = [], 0
    for r, row in enumerate(raw):
        if len(row) != len(raw):
            raise ValueError(
                f"The basis must be square: {len(raw)} rows of {len(raw)} numbers each. Row {r + 1} has {len(row)} numbers."
            )
        numbers = []
        for c, value in enumerate(row):
            number = _number(value)
            if number is None:
                raise TypeError(f"Row {r + 1}, number {c + 1} of your basis is not a whole number.")
            numbers.append(number)
            largest = max(largest, abs(number))
        basis.append(numbers)
    if len(basis) * largest * largest > SCREEN:
        raise ValueError(
            "oracle.reduce refuses this basis: the number of rows times the square of the largest number must be at "
            f"most 2^53 - 1, so that the squared length of every row is exact. Your largest number is {largest}."
        )
    return basis


def reduce_basis(basis):
    """This lab's LLL with the delta of Exhibit 6, checked in exact integer arithmetic."""
    try:
        return lll.reduce(basis, DELTA)
    except lll.ReductionError as error:
        if str(error) == "dependent":
            raise ValueError(
                "oracle.reduce: the rows of your basis are not linearly independent. One row is a combination of the "
                "others, so they do not form a basis."
            ) from None
        if str(error) == "rounds":
            raise RuntimeError("oracle.reduce stopped: this lab's LLL did not finish within 20,000 rounds.") from None
        raise RuntimeError(
            "oracle.reduce could not confirm this reduction in exact integer arithmetic, because some numbers grew "
            "beyond 2^53 during the work. It returns nothing."
        ) from None


def _sent(arguments):
    """What the page receives: no argument is an empty list, one is itself, several are a list."""
    return arguments[0] if len(arguments) == 1 else list(arguments)


class Game:
    """One fresh game. Your program receives this object as `oracle`."""

    def __init__(self, exercise="knapsack-bits", game_round=None):
        if exercise not in EXERCISES:
            raise ValueError(f"choose one of: {', '.join(EXERCISES)}")
        self._round = game_round or draw_round()
        self._info_calls = 0
        self._reduce_calls = 0
        self._reductions = []

    def info(self, *arguments):
        """The public facts: {"weights": [a_1, ..., a_10], "ciphertext": M}."""
        self._info_calls += 1
        if self._info_calls > INFO_LIMIT:
            raise RuntimeError(f"This game allows at most {INFO_LIMIT} calls to oracle.info().")
        argument = _sent(arguments)
        if not isinstance(argument, (list, tuple)) or len(argument) != 0:
            raise TypeError("Call oracle.info() with nothing between the parentheses.")
        return {"weights": list(self._round.key.public_weights), "ciphertext": self._round.ciphertext}

    def reduce(self, *arguments):
        """This lab's LLL (delta 0.99) on a square basis of 2 to 11 rows. At most 2 calls per game."""
        self._reduce_calls += 1
        if self._reduce_calls > REDUCE_LIMIT:
            raise RuntimeError(
                f"This game allows at most {REDUCE_LIMIT} calls to oracle.reduce: one for M and one for sum(a) - M."
            )
        basis = read_basis(_sent(arguments))
        reduced = reduce_basis(basis)
        self._reductions.append((basis, reduced))
        return [list(row) for row in reduced]

    def finish(self, answer):
        bits = read_bits(answer)
        result = evaluate(bits, self._round, self._reductions)
        return explain(result, self._round, self._reductions)


def create_game(exercise):
    return Game(exercise)
