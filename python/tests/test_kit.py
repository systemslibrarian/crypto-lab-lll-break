"""Checks for the take-home kit. Run from this folder's parent: python3 -m unittest discover -s tests"""

import json
import subprocess
import sys
import unittest
from pathlib import Path
from unittest import mock

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.dont_write_bytecode = True

import oracle  # noqa: E402
import run_game  # noqa: E402
from labkit import lll  # noqa: E402

FIXTURE = json.loads((ROOT / "fixtures" / "knapsack-bits.json").read_text(encoding="utf-8"))
PASS1, PASS2, NEITHER = FIXTURE["games"]
SOLUTION = (ROOT / "solutions" / "knapsack_bits.py").read_text(encoding="utf-8")
# The solution without its key idea: it reads the rows of the basis it built, without oracle.reduce.
CONTROL = SOLUTION.replace(
    "reduced = oracle.reduce(lattice_basis(weights, target))", "reduced = lattice_basis(weights, target)"
)


def round_of(game):
    key = oracle.make_key(game["private_weights"], game["modulus"], game["multiplier"])
    return oracle.Round(key, game["bits"], oracle.encrypt(key.public_weights, game["bits"]))


def flip(bits):
    return [1 - bit for bit in bits]


def calls(game, *which):
    """Reductions as the game keeps them, taken from the fixture without running LLL."""
    names = {"M": ("basis", "reduced"), "S": ("complement_basis", "complement_reduced")}
    return [(game[names[w][0]], game[names[w][1]]) for w in which]


def scripted(values):
    left = list(values)

    def below(limit):
        value = left.pop(0)
        if not 0 <= value < limit:
            raise AssertionError(f"scripted value {value} is not below {limit}")
        return value

    return below, left


def program(source, name="program.py"):
    """Compile a program as run_game.py does and return its entry point maker."""
    path = Path(__file__).resolve().parent / name
    code = compile(source, str(path), "exec")

    def start():
        namespace = {"__name__": "__student__"}
        exec(code, namespace)
        return namespace["recover"]

    return start


class ArithmeticTests(unittest.TestCase):
    def test_the_sizes_and_limits_are_those_of_the_page(self):
        self.assertEqual(
            (oracle.WEIGHTS, oracle.SCALE_BITS, oracle.INFO_LIMIT, oracle.REDUCE_LIMIT, oracle.MAX_ROWS, oracle.DELTA),
            (FIXTURE["n"], FIXTURE["scale_bits"], FIXTURE["info_limit"], FIXTURE["reduce_limit"], FIXTURE["max_rows"], FIXTURE["delta"]),
        )

    def test_the_published_merkle_hellman_example(self):
        paper = FIXTURE["merkle_hellman_1978"]
        key = oracle.make_key(paper["private_weights"], paper["modulus"], paper["multiplier"])
        self.assertEqual(key.public_weights, paper["public_weights"])
        self.assertEqual(oracle.encrypt(key.public_weights, paper["bits"]), paper["ciphertext"])
        self.assertEqual(pow(paper["multiplier"], -1, paper["modulus"]), paper["multiplier_inverse"])
        self.assertEqual(paper["multiplier_inverse"] * paper["ciphertext"] % paper["modulus"], paper["transformed_sum"])

    def test_the_games_and_the_reduced_bases_of_the_fixture(self):
        for game in FIXTURE["games"]:
            game_round = round_of(game)
            self.assertEqual(game_round.key.public_weights, game["public_weights"], game["name"])
            self.assertEqual((game_round.ciphertext, sum(game["public_weights"])), (game["ciphertext"], game["sum_of_weights"]))
            self.assertEqual(oracle.game_bases(game_round), [("M", game["basis"]), ("sum(a) - M", game["complement_basis"])])
            self.assertEqual(lll.reduce(game["basis"], oracle.DELTA), game["reduced"], game["name"])
            self.assertEqual(oracle.reduce_basis(game["complement_basis"]), game["complement_reduced"], game["name"])
        for case in FIXTURE["accepted_bases"]:
            self.assertEqual(oracle.reduce_basis(oracle.read_basis(case["basis"])), case["reduced"])


class GameTests(unittest.TestCase):
    def play(self, decision):
        game = FIXTURE["games"][decision["game"]]
        played = oracle.Game("knapsack-bits", round_of(game))
        for basis in decision["reduce"]:
            played.reduce(game["basis"] if basis == "M" else game["complement_basis"] if basis == "sum(a) - M" else basis)
        return played.finish(decision["answer"])

    def test_every_decision_in_the_fixture_is_the_same_as_on_the_page(self):
        for decision in FIXTURE["decisions"]:
            self.assertEqual(self.play(decision), (decision["won"], decision["title"], decision["detail"]))

    def test_each_win_condition_matters_on_its_own(self):
        def conditions(game, bits, reductions):
            result = oracle.evaluate(bits, round_of(game), reductions)
            return result.reduced_the_basis, result.reencrypts, result.from_reduced_basis, result.won

        self.assertEqual(conditions(PASS1, PASS1["bits"], calls(PASS1, "M")), (True, True, True, True))
        self.assertEqual(conditions(PASS2, PASS2["bits"], calls(PASS2, "M", "S")), (True, True, True, True))
        self.assertEqual(conditions(PASS1, PASS1["bits"], []), (False, True, False, False))
        self.assertEqual(conditions(PASS2, PASS2["bits"], calls(PASS2, "M")), (True, True, False, False))
        candidate = flip([int(value != 0) for value in NEITHER["complement_reduced"][1][:10]])
        self.assertEqual(conditions(NEITHER, candidate, calls(NEITHER, "S")), (True, False, True, False))
        self.assertEqual(conditions(PASS1, flip(PASS1["bits"]), calls(PASS1, "M")), (True, False, False, False))
        own = [PASS1["bits"] + [0]] + PASS1["basis"][1:]
        self.assertEqual(conditions(PASS1, PASS1["bits"], [(own, own)]), (False, True, False, False))
        loose = [[1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0]] + PASS1["reduced"][1:]
        self.assertFalse(oracle.evaluate([1, 0, 1] + [0] * 7, round_of(PASS1), [(PASS1["basis"], loose)]).from_reduced_basis)
        negative = [[-value for value in PASS1["reduced"][0]]] + PASS1["reduced"][1:]
        self.assertTrue(oracle.evaluate(PASS1["bits"], round_of(PASS1), [(PASS1["basis"], negative)]).won)

    def test_wrong_answers_and_bases_are_refused_with_the_words_of_the_page(self):
        for case in FIXTURE["refused_answers"]:
            with self.assertRaises((TypeError, ValueError)) as caught:
                oracle.Game("knapsack-bits", round_of(PASS1)).finish(case["answer"])
            self.assertEqual(str(caught.exception), case["error"])
        for case in FIXTURE["refused_bases"]:
            with self.assertRaises((TypeError, ValueError, RuntimeError)) as caught:
                oracle.Game("knapsack-bits", round_of(PASS1)).reduce(case["basis"])
            self.assertEqual(str(caught.exception), case["error"])
        with self.assertRaises(TypeError):
            oracle.Game("knapsack-bits", round_of(PASS1)).finish(bytes(10))
        accepted = oracle.Game("knapsack-bits", round_of(PASS1)).finish(tuple(float(bit) for bit in PASS1["bits"]))
        self.assertEqual(accepted.title, "This game's basis was never reduced")
        # No basis inside the limits needs 20,000 rounds, so this test allows one round only.
        with mock.patch.object(lll, "MAX_ROUNDS", 1), self.assertRaisesRegex(RuntimeError, "did not finish within 20,000 rounds"):
            oracle.Game("knapsack-bits", round_of(PASS1)).reduce(PASS1["basis"])

    def test_info_gives_public_values_only_and_calls_are_limited(self):
        game = oracle.Game("knapsack-bits", round_of(PASS1))
        self.assertEqual(game.info(), {"weights": PASS1["public_weights"], "ciphertext": PASS1["ciphertext"]})
        self.assertEqual(game.info([]), game.info())
        public = [name for name in dir(game) if not name.startswith("_") and name != "finish"]
        self.assertEqual(public, ["info", "reduce"])
        for _ in range(oracle.INFO_LIMIT - 3):
            game.info()
        with self.assertRaisesRegex(RuntimeError, "at most 8 calls to oracle.info"):
            game.info()
        for argument in (("please",), (None,), (1, 2)):
            with self.assertRaisesRegex(TypeError, "nothing between the parentheses"):
                oracle.Game("knapsack-bits", round_of(PASS1)).info(*argument)
        reducing = oracle.Game("knapsack-bits", round_of(PASS1))
        self.assertEqual(reducing.reduce([1, 0], [0, 1]), [[1, 0], [0, 1]])
        self.assertEqual(reducing.reduce([[1, 0], [0, 1]]), [[1, 0], [0, 1]])
        with self.assertRaisesRegex(RuntimeError, "at most 2 calls to oracle.reduce"):
            reducing.reduce([[1, 0], [0, 1]])

    def test_every_game_draws_a_new_key_and_message(self):
        rounds = [oracle.draw_round() for _ in range(12)]
        self.assertEqual(len({tuple(r.key.public_weights) for r in rounds}), 12)
        self.assertGreater(len({tuple(r.bits) for r in rounds}), 1)
        for game_round in rounds:
            private, m = game_round.key.private_weights, game_round.key.modulus
            for i, weight in enumerate(private):
                self.assertTrue((2**i - 1) * 64 + 1 <= weight <= 2**i * 64)
                self.assertGreater(weight, sum(private[:i]))
            self.assertTrue(sum(private) < m <= 2 * sum(private))
            self.assertTrue(any(game_round.bits) and not all(game_round.bits))
            self.assertEqual(game_round.ciphertext, oracle.encrypt(game_round.key.public_weights, game_round.bits))

    def test_the_message_is_drawn_again_when_it_is_all_0_or_all_1(self):
        # With 0 for every random choice the key takes 12: 10 private weights, m and w = 2.
        below, left = scripted([0] * 12 + [0] * 10 + [1] * 10 + [0, 1, 1, 0, 1, 0, 0, 1, 0, 1])
        game_round = oracle.draw_round(below)
        self.assertEqual((game_round.bits, game_round.key.multiplier, left), ([0, 1, 1, 0, 1, 0, 0, 1, 0, 1], 2, []))


class ProgramTests(unittest.TestCase):
    def test_the_solution_wins_fresh_games_and_the_control_and_starter_do_not(self):
        self.assertNotEqual(CONTROL, SOLUTION)
        solution, control = program(SOLUTION), program(CONTROL)
        for _ in range(3):
            self.assertTrue(run_game.play(solution(), "knapsack-bits").won)
            self.assertEqual(run_game.play(control(), "knapsack-bits").title, "This game's basis was never reduced")

    def test_trying_every_message_wins_only_after_the_right_reduction(self):
        # The game sees the calls and the answer, not how the bits were found. The README says so.
        search = (
            "def recover(oracle):\n"
            "    info = oracle.info()\n"
            "    weights, M = info['weights'], info['ciphertext']\n"
            "    for number in range(1, 1023):\n"
            "        bits = [number >> i & 1 for i in range(10)]\n"
            "        if sum(w for w, b in zip(weights, bits) if b) == M:\n"
            "            return bits\n"
        )
        self.assertEqual(run_game.play(program(search)(), "knapsack-bits").title, "This game's basis was never reduced")
        with mock.patch.object(oracle, "draw_round", lambda: round_of(PASS1)):
            reduced = search.replace("    for number", f"    oracle.reduce({PASS1['basis']})\n    for number")
            self.assertTrue(run_game.play(program(reduced)(), "knapsack-bits").won)
            planted = search.replace("            return bits", f"            oracle.reduce({PASS1['basis'][:-1]} + [bits + [0]])\n            return bits")
            self.assertEqual(run_game.play(program(planted)(), "knapsack-bits").title, "This game's basis was never reduced")

    def test_the_command_line_counts_the_wins(self):
        for folder, line in (("solutions", "knapsack-bits: 2/2 wins"), ("starters", "knapsack-bits: 0/2 wins")):
            command = [sys.executable, "-B", str(ROOT / "run_game.py"), str(ROOT / folder / "knapsack_bits.py"), "--trials", "2"]
            done = subprocess.run(command, capture_output=True, text=True, check=True)
            self.assertIn(line, done.stdout)


if __name__ == "__main__":
    unittest.main()
