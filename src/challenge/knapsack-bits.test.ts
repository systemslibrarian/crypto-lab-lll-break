/**
 * The rules of the Challenge game. The expected values in the fixture were made with an
 * exact-arithmetic script (Python fractions), not with this lab's code, and the Python kit
 * has to reproduce the same file.
 */
import type { StudentGame } from 'crypto-lab-hidden-bit/experiments';
import { describe, expect, it, vi } from 'vitest';

import fixtureText from '../../python/fixtures/knapsack-bits.json?raw';
import mainSource from '../main.ts?raw';
import {
  arithmeticBudget,
  decryptWithTrapdoor,
  derivePublicWeights,
  encryptBits,
  enumerateSolutions,
  isSuperincreasing,
  modInverse,
  sumOf,
  type MerkleHellmanPrivateKey,
} from '../knapsack';
import { lllReduce } from '../lll';
import { setSeed } from '../rng';
import {
  INFO_LIMIT,
  MAX_ROWS,
  REDUCE_DELTA,
  REDUCE_LIMIT,
  SCALE_BITS,
  WEIGHTS,
  createKnapsackChallenge,
  drawRound,
  evaluateBits,
  explainBits,
  gameBases,
  readBasis,
  readBits,
  reduceBasis,
  type KnapsackRound,
  type Reduction,
} from './knapsack-bits';

type Matrix = number[][];
interface FixtureGame {
  name: string;
  private_weights: number[];
  modulus: number;
  multiplier: number;
  multiplier_inverse: number;
  bits: number[];
  public_weights: number[];
  ciphertext: number;
  sum_of_weights: number;
  basis: Matrix;
  reduced: Matrix;
  rows_with_the_bits: number[];
  complement_basis: Matrix;
  complement_reduced: Matrix;
  complement_rows_with_the_bits: number[];
  messages_with_this_ciphertext: number;
}
const fixture = JSON.parse(fixtureText) as {
  n: number; scale_bits: number; info_limit: number; reduce_limit: number; max_rows: number; delta: number;
  merkle_hellman_1978: {
    private_weights: number[]; modulus: number; multiplier: number; multiplier_inverse: number;
    public_weights: number[]; bits: number[]; ciphertext: number; transformed_sum: number;
  };
  games: FixtureGame[];
  decisions: { game: number; reduce: (string | Matrix)[]; answer: number[]; won: boolean; title: string; detail: string }[];
  refused_answers: { answer: unknown; error: string }[];
  refused_bases: { basis: unknown; error: string }[];
  accepted_bases: { basis: Matrix; reduced: Matrix }[];
};
const [PASS1, PASS2, NEITHER] = fixture.games as [FixtureGame, FixtureGame, FixtureGame];

const privateKey = (game: { private_weights: number[]; modulus: number; multiplier: number }): MerkleHellmanPrivateKey => ({
  privateWeights: game.private_weights.map(BigInt),
  modulus: BigInt(game.modulus),
  multiplier: BigInt(game.multiplier),
  multiplierInverse: modInverse(BigInt(game.multiplier), BigInt(game.modulus))!,
});

/** A fixture game as a round, made with the lab's own key and encryption functions. */
function roundOf(game: FixtureGame): KnapsackRound {
  const key = privateKey(game);
  const publicWeights = derivePublicWeights(key);
  return { keyPair: { privateKey: key, publicWeights }, bits: game.bits, ciphertext: encryptBits(publicWeights, game.bits) };
}

const flip = (bits: readonly number[]): number[] => bits.map((bit) => 1 - bit);
type Info = { weights: number[]; ciphertext: number };
const info = async (game: StudentGame<number[]>): Promise<Info> => (await game.oracles.info([])) as unknown as Info;
const reduce = async (game: StudentGame<number[]>, basis: unknown): Promise<Matrix> =>
  (await game.oracles.reduce(basis)) as unknown as Matrix;
const play = async (game: StudentGame<number[]>, answer: unknown) => game.finish(game.parseResult(answer));

/** Reductions as a game log would hold them, made from the fixture without running LLL. */
const calls = (game: FixtureGame, ...which: ('M' | 'S')[]): Reduction[] =>
  which.map((target) => target === 'M'
    ? { basis: game.basis, reduced: game.reduced }
    : { basis: game.complement_basis, reduced: game.complement_reduced });

/** Basis (2.4) built as a student builds it: one row per weight, then the target. */
const studentBasis = (weights: readonly number[], target: number): Matrix => [
  ...weights.map((weight, i) => [...weights.map((_, j) => (i === j ? 1 : 0)), -weight]),
  [...weights.map(() => 0), target],
];

/** The worked solution, written again here: two passes, a row of 0 and one value gives bits. */
async function attack(game: StudentGame<number[]>, withReduction = true): Promise<number[]> {
  const { weights, ciphertext } = await info(game);
  const total = weights.reduce((a, b) => a + b, 0);
  for (const [target, flipped] of [[ciphertext, false], [total - ciphertext, true]] as const) {
    const basis = studentBasis(weights, target);
    const rows = withReduction ? await reduce(game, basis) : basis;
    for (const row of rows) {
      const values = new Set(row.slice(0, WEIGHTS).filter((value) => value !== 0));
      if (values.size !== 1) continue;
      const bits: number[] = row.slice(0, WEIGHTS).map((value) => (value === 0) === flipped ? 1 : 0);
      if (bits.reduce((sum, bit, i) => sum + bit * weights[i]!, 0) === ciphertext) return bits;
    }
  }
  return weights.map(() => 0);
}

const NEVER = "This game's basis was never reduced";
const WRONG = 'These bits do not encrypt to the ciphertext';
const NOT_ROW = 'These bits did not come out of the reduced basis';
const WIN = 'Message bits recovered from public data alone';

// Each LLL run on an 11 x 11 basis takes a fraction of a second, so a busy computer gets more time.
describe('Knapsack bits Challenge', { timeout: 120_000 }, () => {
  it('pins the sizes, the limits and what info() discloses', async () => {
    expect([WEIGHTS, SCALE_BITS, INFO_LIMIT, REDUCE_LIMIT, MAX_ROWS, REDUCE_DELTA]).toEqual([
      fixture.n, fixture.scale_bits, fixture.info_limit, fixture.reduce_limit, fixture.max_rows, fixture.delta,
    ]);
    // The same LLL constant as Exhibit 6.
    expect(mainSource).toContain(`const MH_DELTA = ${REDUCE_DELTA};`);
    const given = await info(createKnapsackChallenge({ round: roundOf(PASS1) }));
    expect(given).toEqual({ weights: PASS1.public_weights, ciphertext: PASS1.ciphertext });
    const text = JSON.stringify(given);
    for (const secret of [PASS1.modulus, PASS1.multiplier, PASS1.multiplier_inverse, ...PASS1.private_weights.slice(3)]) {
      expect(text).not.toContain(String(secret));
    }
  });

  it('reproduces the published Merkle-Hellman example and the exact LLL fixture', () => {
    const paper = fixture.merkle_hellman_1978;
    const key = privateKey(paper);
    expect(key.multiplierInverse).toBe(BigInt(paper.multiplier_inverse));
    const publicWeights = derivePublicWeights(key);
    expect(publicWeights.map(Number)).toEqual(paper.public_weights);
    expect(Number(encryptBits(publicWeights, paper.bits))).toBe(paper.ciphertext);
    const decrypted = decryptWithTrapdoor(key, BigInt(paper.ciphertext));
    expect([Number(decrypted.transformedSum), decrypted.bits]).toEqual([paper.transformed_sum, paper.bits]);

    for (const game of fixture.games) {
      const round = roundOf(game);
      expect(round.keyPair.publicWeights.map(Number), game.name).toEqual(game.public_weights);
      expect([Number(round.ciphertext), Number(sumOf(round.keyPair.publicWeights))]).toEqual([game.ciphertext, game.sum_of_weights]);
      expect(gameBases(round)).toEqual([
        { target: 'M', basis: game.basis },
        { target: 'sum(a) - M', basis: game.complement_basis },
      ]);
      expect(lllReduce(game.basis, REDUCE_DELTA).reducedBasis, game.name).toEqual(game.reduced);
      expect(reduceBasis(game.complement_basis), game.name).toEqual(game.complement_reduced);
      expect(enumerateSolutions(round.keyPair.publicWeights, round.ciphertext).count).toBe(game.messages_with_this_ciphertext);
    }
    for (const { basis, reduced } of fixture.accepted_bases) expect(reduceBasis(readBasis(basis))).toEqual(reduced);
  });

  it('gives every decision in the fixture the expected result, title and explanation', async () => {
    for (const { game: index, reduce: bases, answer, won, title, detail } of fixture.decisions) {
      const game = fixture.games[index]!;
      const challenge = createKnapsackChallenge({ round: roundOf(game) });
      for (const basis of bases) {
        const sent = basis === 'M' ? game.basis : basis === 'sum(a) - M' ? game.complement_basis : basis;
        await reduce(challenge, sent);
      }
      const outcome = await play(challenge, answer);
      expect({ won: outcome.won, title: outcome.title, detail: outcome.detail }).toEqual({ won, title, detail });
    }
  });

  it('is won by the lattice attack in fresh games and never without the reduction', async () => {
    for (let trial = 0; trial < 3; trial += 1) {
      const game = createKnapsackChallenge();
      expect(await play(game, await attack(game))).toMatchObject({ won: true, title: WIN });
      // The same program without oracle.reduce reads the rows of the basis it built.
      const control = createKnapsackChallenge();
      expect(await play(control, await attack(control, false))).toMatchObject({ won: false, title: NEVER });
    }
  });

  it('draws a new key and a new message for every game', async () => {
    const [first, second] = [await info(createKnapsackChallenge()), await info(createKnapsackChallenge())];
    expect(first.weights).not.toEqual(second.weights);
    const rounds = Array.from({ length: 12 }, () => drawRound());
    expect(new Set(rounds.map((round) => round.keyPair.publicWeights.join())).size).toBe(12);
    // Twelve messages of 10 bits: all equal happens with probability below 1 in 10^30.
    expect(new Set(rounds.map((round) => round.bits.join(''))).size).toBeGreaterThan(1);
    for (const { keyPair, bits, ciphertext } of rounds) {
      const { privateWeights, modulus } = keyPair.privateKey;
      expect(privateWeights).toHaveLength(WEIGHTS);
      privateWeights.forEach((weight, i) => {
        const step = 1n << BigInt(i);
        expect(weight >= (step - 1n) * 64n + 1n && weight <= step * 64n).toBe(true);
      });
      expect(isSuperincreasing(privateWeights)).toBe(true);
      expect(modulus > sumOf(privateWeights) && modulus <= 2n * sumOf(privateWeights)).toBe(true);
      expect(derivePublicWeights(keyPair.privateKey)).toEqual(keyPair.publicWeights);
      expect(bits).toHaveLength(WEIGHTS);
      expect(bits.every((bit) => bit === 0) || bits.every((bit) => bit === 1)).toBe(false);
      expect(ciphertext).toBe(encryptBits(keyPair.publicWeights, bits));
      expect(arithmeticBudget(keyPair.publicWeights, ciphertext).withinBudget).toBe(true);
    }
  });

  it('draws from the browser, not from the seeded stream of Reproducible Labs', () => {
    try {
      setSeed(7);
      const first = drawRound();
      setSeed(7);
      const second = drawRound();
      expect(second.keyPair.publicWeights).not.toEqual(first.keyPair.publicWeights);
    } finally {
      setSeed(null);
    }
  });

  it('draws the message again when it is all 0 or all 1', () => {
    // With 0 for every random word, the key takes 12 words: 10 private weights, m and w = 2.
    const words = [...Array(12).fill(0), ...Array(10).fill(0), ...Array(10).fill(1), 0, 1, 1, 0, 1, 0, 0, 1, 0, 1];
    let used = 0;
    const round = drawRound(() => {
      if (used >= words.length) throw new Error('no more scripted words');
      return words[used++]!;
    });
    expect(used).toBe(words.length);
    expect(round.bits).toEqual([0, 1, 1, 0, 1, 0, 0, 1, 0, 1]);
    expect(round.keyPair.privateKey.multiplier).toBe(2n);
  });

  it('needs bits that encrypt to M and that come out of a reduced basis of this game, each on its own', () => {
    const conditions = (game: FixtureGame, bits: number[], reductions: Reduction[]) => {
      const { reducedTheBasis, reencrypts, fromReducedBasis, won } = evaluateBits(bits, roundOf(game), reductions);
      return { reducedTheBasis, reencrypts, fromReducedBasis, won };
    };
    const all = { reducedTheBasis: true, reencrypts: true, fromReducedBasis: true, won: true };
    expect(conditions(PASS1, PASS1.bits, calls(PASS1, 'M'))).toEqual(all);
    expect(conditions(PASS1, PASS1.bits, calls(PASS1, 'S'))).toEqual(all);
    expect(conditions(PASS2, PASS2.bits, calls(PASS2, 'M', 'S'))).toEqual(all);
    // Right bits, but found without the lattice.
    expect(conditions(PASS1, PASS1.bits, [])).toEqual({ ...all, reducedTheBasis: false, fromReducedBasis: false, won: false });
    expect(conditions(PASS2, PASS2.bits, calls(PASS2, 'M'))).toEqual({ ...all, fromReducedBasis: false, won: false });
    // Bits read from a reduced row of this game that do not encrypt to M.
    const candidate = flip(NEITHER.complement_reduced[1]!.slice(0, WEIGHTS).map((value) => (value === 0 ? 0 : 1)));
    expect(conditions(NEITHER, candidate, calls(NEITHER, 'S'))).toEqual({ ...all, reencrypts: false, won: false });
    // A row of the M basis read as flipped, and a row of the sum(a) - M basis read without flipping.
    expect(conditions(PASS1, flip(PASS1.bits), calls(PASS1, 'M'))).toEqual({ ...all, reencrypts: false, fromReducedBasis: false, won: false });
    expect(conditions(PASS2, flip(PASS2.bits), calls(PASS2, 'S'))).toEqual({ ...all, reencrypts: false, fromReducedBasis: false, won: false });
    // A basis that contains (bits, 0) but is not basis (2.4) of this game does not count.
    const own = [[...PASS1.bits, 0], ...PASS1.basis.slice(1)];
    expect(conditions(PASS1, PASS1.bits, [{ basis: own, reduced: own }])).toEqual({ ...all, reducedTheBasis: false, fromReducedBasis: false, won: false });
    // A row such as (1, 0, 2, ...) does not carry the bits (1, 0, 1, ...).
    const loose = [[1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0], ...PASS1.reduced.slice(1)];
    expect(conditions(PASS1, [1, 0, 1, 0, 0, 0, 0, 0, 0, 0], [{ basis: PASS1.basis, reduced: loose }]).fromReducedBasis).toBe(false);
    // A row whose first 10 numbers are all 0 gives no bits.
    const zeros = [[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5], ...PASS1.reduced.slice(1)];
    expect(conditions(PASS1, Array(10).fill(0), [{ basis: PASS1.basis, reduced: zeros }]).fromReducedBasis).toBe(false);
    // The same rows in another order are not basis (2.4), although they make the same lattice.
    const turned = [...PASS1.basis].reverse();
    expect(conditions(PASS1, PASS1.bits, [{ basis: turned, reduced: PASS1.reduced }])).toEqual({ ...all, reducedTheBasis: false, fromReducedBasis: false, won: false });
    // The row with -1 instead of 1 gives the same bits.
    const negative = [PASS1.reduced[0]!.map((value) => -value), ...PASS1.reduced.slice(1)];
    expect(conditions(PASS1, PASS1.bits, [{ basis: PASS1.basis, reduced: negative }])).toEqual(all);
  });

  it('names the first thing that went wrong in plain words', () => {
    const say = (game: FixtureGame, bits: number[], reductions: Reduction[]): string => {
      const round = roundOf(game);
      const { title, detail } = explainBits(evaluateBits(bits, round, reductions), round, reductions);
      return `${title}: ${detail}`;
    };
    expect(say(PASS1, PASS1.bits, calls(PASS1, 'M'))).toBe(`${WIN}: Row 1 of the reduced basis for M gives these bits, and they encrypt to M = 258980. This key encrypts no other message of 10 bits to M, so these are the bits that were sent.`);
    expect(say(PASS2, PASS2.bits, calls(PASS2, 'M', 'S'))).toBe(`${WIN}: Row 1 of the reduced basis for sum(a) - M gives these bits after every bit is flipped, and they encrypt to M = 22233. This key encrypts no other message of 10 bits to M, so these are the bits that were sent.`);
    const moved = [PASS1.reduced[1]!, PASS1.reduced[0]!, ...PASS1.reduced.slice(2)];
    expect(say(PASS1, PASS1.bits, [{ basis: PASS1.basis, reduced: moved }])).toContain('Row 2 of the reduced basis for M gives these bits');
    expect(say(PASS1, PASS1.bits, [])).toBe(`${NEVER}: Your program did not call oracle.reduce. Build basis (2.4) from the public weights and M, and reduce it. This game counts only bits that a row of the reduced basis gives, because it measures the lattice attack.`);
    const signs = PASS1.basis.map((row, r) => (r < WEIGHTS ? [...row.slice(0, WEIGHTS), -row[WEIGHTS]!] : row));
    expect(say(PASS1, PASS1.bits, [{ basis: signs, reduced: signs }])).toBe(`${NEVER}: No call to oracle.reduce used basis (2.4) of this game, for M or for sum(a) - M. In call 1 of oracle.reduce, row 1, number 11 is 87486, but basis (2.4) has -87486 there. This game needs exactly basis (2.4), with the same signs and the same order of rows.`);
    const lastRow = [...PASS1.basis.slice(0, WEIGHTS), [...Array(WEIGHTS).fill(0), 1]];
    expect(say(PASS1, PASS1.bits, [{ basis: lastRow, reduced: lastRow }])).toContain('In call 1 of oracle.reduce, row 11, number 11 is 1, but basis (2.4) has 258980 there.');
    // A small example tried first is passed over: the words are about the call that sent 11 rows.
    const example = { basis: [[1, 0, -5], [0, 1, -7], [0, 0, 12]], reduced: [[1, 0, -5], [0, 1, -7], [0, 0, 12]] };
    expect(say(PASS1, PASS1.bits, [example, { basis: lastRow, reduced: lastRow }])).toContain('In call 2 of oracle.reduce, row 11, number 11 is 1, but basis (2.4) has 258980 there.');
    expect(say(PASS1, PASS1.bits, [example, example])).toContain('Call 1 of oracle.reduce sent 3 rows, but basis (2.4) for 10 weights has 11.');
    expect(say(PASS1, PASS1.bits, [{ basis: PASS1.basis.slice(1), reduced: PASS1.basis.slice(1) }])).toContain('Call 1 of oracle.reduce sent 10 rows, but basis (2.4) for 10 weights has 11.');
    expect(say(PASS1, Array(10).fill(0), calls(PASS1, 'M'))).toBe(`${WRONG}: The weights where your bits are 1 add up to 0, but the ciphertext M is 258980.`);
    expect(say(PASS1, flip(PASS1.bits), calls(PASS1, 'M'))).toBe(`${WRONG}: The weights where your bits are 1 add up to 185883, but the ciphertext M is 258980.`);
    expect(say(NEITHER, NEITHER.bits, calls(NEITHER, 'M', 'S'))).toBe(`${NOT_ROW}: They encrypt to M, but no row that oracle.reduce returned for basis (2.4) of this game gives them. A row gives bits when only one number other than 0 appears among its first 10 numbers: then 0 means bit 0, and the other number means bit 1. For the basis with sum(a) - M, flip every bit.`);
  });

  it('refuses answers of the wrong shape with the words in the fixture', async () => {
    for (const { answer, error } of fixture.refused_answers) {
      expect(() => readBits(answer), JSON.stringify(answer)).toThrow(error);
      const game = createKnapsackChallenge({ round: roundOf(PASS1) });
      expect(() => game.parseResult(answer)).toThrow(error);
    }
    expect(() => readBits(new Uint8Array(10))).toThrow('recover(oracle) must return a list of 10 bits, each 0 or 1, for example [0, 1, 1, 0, 1, 0, 0, 1, 0, 1].');
    expect(readBits([0, 1, 1, 0, 1, 0, 0, 1, -0, 1])).toEqual(PASS1.bits);
  });

  it('checks every basis before it reduces it, with the words in the fixture', async () => {
    for (const { basis, error } of fixture.refused_bases) {
      const game = createKnapsackChallenge({ round: roundOf(PASS1) });
      await expect(reduce(game, basis), JSON.stringify(basis)).rejects.toThrow(error);
    }
    expect(readBasis([[67108863, 0], [0, 1]])).toEqual([[67108863, 0], [0, 1]]);
    expect(readBasis([[1, 0], [0, -0]])).toEqual([[1, 0], [0, 0]]);
  });

  it('explains a reduction that does not finish', async () => {
    // No basis inside the limits was found that needs more than 1,600 of the 20,000 rounds, so the reducer is replaced here.
    const stopped = (message: string) => async (original: () => Promise<object>) => ({ ...(await original()), lllReduce: () => { throw new Error(message); } });
    try {
      for (const [message, words] of [
        ['LLL did not converge within operation bound', "oracle.reduce stopped: this lab's LLL did not finish within 20,000 rounds."],
        ['another error', 'another error'],
      ] as const) {
        vi.resetModules();
        vi.doMock('../lll', stopped(message));
        const { reduceBasis: reduceWithMock } = await import('./knapsack-bits');
        expect(() => reduceWithMock([[1, 0], [0, 1]])).toThrow(new Error(words));
      }
    } finally {
      vi.doUnmock('../lll');
      vi.resetModules();
    }
  });

  it('stops the game on an argument to info(), too many calls or a call after an error', async () => {
    const asking = createKnapsackChallenge({ round: roundOf(PASS1) });
    await expect(asking.oracles.info('please')).rejects.toThrow('Call oracle.info() with nothing between the parentheses.');
    await expect(asking.oracles.info([])).rejects.toThrow('This game has ended');
    await expect(createKnapsackChallenge({ round: roundOf(PASS1) }).oracles.info(null)).rejects.toThrow('nothing between the parentheses');

    const reading = createKnapsackChallenge({ round: roundOf(PASS1) });
    for (let call = 0; call < INFO_LIMIT; call += 1) await info(reading);
    await expect(reading.oracles.info([])).rejects.toThrow(`at most ${INFO_LIMIT} calls to oracle.info()`);

    const reducing = createKnapsackChallenge({ round: roundOf(PASS1) });
    for (let call = 0; call < REDUCE_LIMIT; call += 1) expect(await reduce(reducing, [[1, 0], [0, 1]])).toEqual([[1, 0], [0, 1]]);
    await expect(reduce(reducing, [[1, 0], [0, 1]])).rejects.toThrow(`at most ${REDUCE_LIMIT} calls to oracle.reduce`);
    await expect(reducing.finish(PASS1.bits)).rejects.toThrow('This game has ended');

    // Every allowed call fits into one game, and the next one is refused with its own words.
    const full = createKnapsackChallenge({ round: roundOf(PASS1) });
    for (let call = 0; call < INFO_LIMIT; call += 1) await info(full);
    for (let call = 0; call < REDUCE_LIMIT; call += 1) await reduce(full, [[1, 0], [0, 1]]);
    await expect(full.oracles.info([])).rejects.toThrow(`at most ${INFO_LIMIT} calls to oracle.info()`);
  });

  it('records the public values, the answer and each condition with the result', async () => {
    const game = createKnapsackChallenge({ round: roundOf(PASS2) });
    await info(game);
    await reduce(game, PASS2.basis);
    await reduce(game, PASS2.complement_basis);
    const outcome = await play(game, PASS2.bits);
    expect(outcome.record).toEqual({
      exercise: 'knapsack-bits',
      public_weights: PASS2.public_weights,
      ciphertext: PASS2.ciphertext,
      returned_bits: PASS2.bits,
      ciphertext_of_returned_bits: PASS2.ciphertext,
      sent_bits: PASS2.bits,
      reduce_calls: 2,
      reduced_this_games_basis: true,
      encrypts_to_the_ciphertext: true,
      from_the_reduced_basis: true,
      basis_with_the_bits: 'sum(a) - M',
      row_with_the_bits: 1,
    });
    expect(outcome.queries.map((query) => query.method)).toEqual(['info (public)', 'reduce (public)', 'reduce (public)']);
    const brute = createKnapsackChallenge({ round: roundOf(PASS1) });
    expect((await play(brute, PASS1.bits)).record).toMatchObject({
      reduce_calls: 0, reduced_this_games_basis: false, encrypts_to_the_ciphertext: true,
      from_the_reduced_basis: false, basis_with_the_bits: null, row_with_the_bits: null,
    });
  });
});
