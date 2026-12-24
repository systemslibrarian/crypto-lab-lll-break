# LLL Break Python kit

This kit plays the same game as the
[Challenge on the page](https://systemslibrarian.github.io/crypto-lab-lll-break/#challenge),
on your own computer. You need Python 3.10 or newer. There is nothing to install.

## Start here

1. Open `starters/knapsack_bits.py` and read it. It already prints the public weights and the
   ciphertext, and it has a small `encrypt()` to check an answer.
2. Run it. It returns ten zeros and never calls `oracle.reduce`, so it wins no games yet.

   ```sh
   python3 run_game.py starters/knapsack_bits.py
   ```

3. Change the program until it wins.

On Windows, type `py` instead of `python3`.

## The exercise

Every game makes a new toy Merkle-Hellman key with 10 public weights a_1 to a_10, and encrypts a
new random message of 10 bits x_1 to x_10. The ciphertext is the sum of the public weights whose
bit is 1:

    M = x_1 * a_1 + x_2 * a_2 + ... + x_10 * a_10

The private key (the superincreasing weights, m and w) is never given to your program. Each
public weight has at most 17 bits, so the density 10 / log2(largest weight) is about 0.61.

| Call | What it does |
| --- | --- |
| `oracle.info()` | returns `{"weights": [a_1, ..., a_10], "ciphertext": M}`. Free, at most 8 times per game. |
| `oracle.reduce(basis)` | runs this lab's LLL reduction (delta 0.99) and returns the reduced rows. At most 2 times per game. |

`basis` is a square list of rows of whole numbers, from 2 to 11 rows, for example
`[[1, 0, -5], [0, 1, -7], [0, 0, 12]]`. The rows must be linearly independent. The number of rows
times the square of the largest number must be at most 2^53 - 1, so that the squared length of every
row is exact.

Basis (2.4) of Lagarias and Odlyzko, as Exhibit 6 on the page prints it, has 11 rows of 11 numbers:

    row i  (i = 1 to 10):  1 in place i, 0 in the other first 10 places, and -a_i in place 11
    row 11:                0 in the first 10 places, and M in place 11

Your program returns a list of 10 numbers, each 0 or 1: bit i belongs to weight a_i, in the
order that `info()` gives them, for example `[0, 1, 1, 0, 1, 0, 0, 1, 0, 1]`.

You win a game when both of these are true:

1. Your bits encrypt to M.
2. They come out of a row that `oracle.reduce` returned for basis (2.4) of this game: for M as
   they are, or for the target sum(a) - M with every bit flipped. A row gives bits when only
   one number other than 0, such as 1 or -1, appears among its first 10 numbers: then 0 means
   bit 0, and the other number means bit 1.

Use exactly basis (2.4), with the same signs and the same order of rows. Other bases can also work
for this attack, but this game does not count them.

The second rule is there because 10 bits are only 1,024 messages, so a program could also try
them all. This game measures the lattice attack, so a program that never reduces basis (2.4) of
the game cannot win, even with the right bits. The game compares your bits with the reduced rows,
but it cannot see how you found them. Read them out of a row: with 100 weights, no program could
try every message.

An exception, a wrong return type, a third call of `oracle.reduce` or a ninth call of `oracle.info()`
stops the run as an error. It is never counted as a win.

`run_game.py` prints what happened in each game, then your success rate with a 95% interval.
Add `--trials 20` to play more games.

As on the page, your program runs in its own Python process and gets only the methods of the oracle.
The secret values stay in the other process. Your program may use 4 seconds for each game. An error, a
broken rule or more time than that ends the whole run, and the stopped game is not a win and not a loss.

## What is in the kit

- `starters/`: the program for you to finish.
- `solutions/`: one worked answer. Try it yourself first.
- `oracle.py`: the key generation, the game and its rules.
- `run_game.py`: plays the games and counts the wins.
- `labkit/separate_process.py`: runs your program in its own process.
- `labkit/`: the kit's copy of the page's LLL reduction and small helper functions. You do not
  need to read them.
- `tests/` and `fixtures/`: checks for the kit itself. Run them with
  `python3 -m unittest discover -s tests`.

Merkle-Hellman is historical and broken. These keys are tiny teaching keys, and this result says
nothing about lattice-based standards such as ML-KEM.
