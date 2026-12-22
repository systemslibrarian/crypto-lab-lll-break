/**
 * Challenge game: read the message bits of a toy Merkle-Hellman ciphertext out of an
 * LLL-reduced lattice basis, from public data alone.
 *
 * Every game makes a new key with the lab's own `generateKeyPair` and encrypts a new random
 * message with `encryptBits`. The student's program receives the public weights and the
 * ciphertext. It may hand a basis to `oracle.reduce`, which runs this lab's own `lllReduce`
 * (the engine of Exhibits 3, 4 and 6) and checks the result with `verifyExactLatticeTransform`.
 * The answer is judged with `verifyCandidate`, `lagariasOdlyzkoBasis` and `readCandidateBits`.
 * Nothing here repeats their rules.
 *
 * Why the basis is part of the win: the lab's key generator allows at most 24 weights, and its
 * exact-arithmetic screen about 20, so trying every message (or meeting in the middle) always
 * fits in the time limit. The game therefore also checks the lattice route: the program must
 * reduce basis (2.4) of this game, and a row that came back must hold the bits. The judge sees
 * the calls and the answer, not how the program chose its bits. So a program that reduces the
 * right basis and then tries every message wins too, and the page says so.
 */
import {
  createBudgetedGame,
  type KitJudgement,
  type KitLogEntry,
  type StudentGame,
  type WireValue,
} from 'crypto-lab-hidden-bit/experiments';

import {
  encryptBits,
  generateKeyPair,
  lagariasOdlyzkoBasis,
  readCandidateBits,
  sumOf,
  verifyCandidate,
  verifyExactLatticeTransform,
  type MerkleHellmanKeyPair,
} from '../knapsack';
import { lllReduce } from '../lll';

/** n: the number of public weights and message bits. */
export const WEIGHTS = 10;
/** k: the private-weight scale of Exhibit 6, in bits. Density is then about 0.61. */
export const SCALE_BITS = 6;
/** `oracle.info()` is free and always returns the same values within one game. */
export const INFO_LIMIT = 8;
/** One call for the ciphertext M and one for sum(a) - M, as in the two passes of Exhibit 6. */
export const REDUCE_LIMIT = 2;
/** The largest basis `oracle.reduce` takes: basis (2.4) has n + 1 rows. */
export const MAX_ROWS = WEIGHTS + 1;
/** The LLL constant that Exhibit 6 uses. */
export const REDUCE_DELTA = 0.99;

export type Target = 'M' | 'sum(a) - M';

/** One game: a key pair, the message that was sent and its ciphertext. */
export interface KnapsackRound {
  readonly keyPair: MerkleHellmanKeyPair;
  readonly bits: readonly number[];
  readonly ciphertext: bigint;
}

/** One call of `oracle.reduce`: what the program sent and what came back. */
export interface Reduction {
  readonly basis: readonly (readonly number[])[];
  readonly reduced: readonly (readonly number[])[];
}

/** Fresh randomness from the browser, never the page's seeded stream of Reproducible Labs. */
const cryptoWord = (): number => globalThis.crypto.getRandomValues(new Uint32Array(1))[0]!;

/** A new key and a new message, not all 0 and not all 1 (Algorithm SV needs 1 <= M < sum(a)). */
export function drawRound(next: () => number = cryptoWord): KnapsackRound {
  const keyPair = generateKeyPair(WEIGHTS, SCALE_BITS, next);
  let bits: number[];
  do {
    bits = Array.from({ length: WEIGHTS }, () => next() & 1);
  } while (bits.every((bit) => bit === 0) || bits.every((bit) => bit === 1));
  return { keyPair, bits, ciphertext: encryptBits(keyPair.publicWeights, bits) };
}

const sameMatrix = (a: readonly (readonly number[])[], b: readonly (readonly number[])[]): boolean =>
  a.length === b.length && a.every((row, r) => row.length === b[r]!.length && row.every((value, c) => value === b[r]![c]));

const sameBits = (a: readonly number[], b: readonly number[]): boolean =>
  a.length === b.length && a.every((bit, index) => bit === b[index]);

/** Basis (2.4) of this game for both targets, in the order of the two passes. */
export function gameBases(round: KnapsackRound): { readonly target: Target; readonly basis: number[][] }[] {
  const { publicWeights } = round.keyPair;
  return [
    { target: 'M', basis: lagariasOdlyzkoBasis(publicWeights, round.ciphertext) },
    { target: 'sum(a) - M', basis: lagariasOdlyzkoBasis(publicWeights, sumOf(publicWeights) - round.ciphertext) },
  ];
}

export interface KnapsackEvaluation {
  /** Some call of oracle.reduce received basis (2.4) of this game. Explains a failed fromReducedBasis. */
  readonly reducedTheBasis: boolean;
  /** Win condition 1: the weights where the bits are 1 add up to the ciphertext. */
  readonly reencrypts: boolean;
  /** Win condition 2: a row returned for basis (2.4) gives these bits (flipped for sum(a) - M). */
  readonly fromReducedBasis: boolean;
  readonly won: boolean;
  /** The ciphertext of the returned bits. */
  readonly sum: bigint;
  /** Where the bits came from, when they did. `row` counts from 0. */
  readonly target: Target | null;
  readonly row: number | null;
}

/** Judge one answer with the lab's own functions and state each win condition separately. */
export function evaluateBits(
  bits: readonly number[],
  round: KnapsackRound,
  reductions: readonly Reduction[],
): KnapsackEvaluation {
  const { publicWeights } = round.keyPair;
  const reencrypts = verifyCandidate(publicWeights, round.ciphertext, bits);
  let reducedTheBasis = false;
  let target: Target | null = null;
  let row: number | null = null;
  for (const call of reductions) {
    for (const own of gameBases(round)) {
      if (!sameMatrix(call.basis, own.basis)) continue;
      reducedTheBasis = true;
      if (row !== null) continue;
      const found = call.reduced.findIndex((reducedRow) => {
        const read = readCandidateBits(reducedRow, WEIGHTS);
        if (read.bits === null) return false;
        const candidate = own.target === 'M' ? read.bits : read.bits.map((bit) => 1 - bit);
        return sameBits(candidate, bits);
      });
      if (found >= 0) {
        target = own.target;
        row = found;
      }
    }
  }
  const fromReducedBasis = row !== null;
  return {
    reducedTheBasis,
    reencrypts,
    fromReducedBasis,
    won: reencrypts && fromReducedBasis,
    sum: encryptBits(publicWeights, bits),
    target,
    row,
  };
}

/**
 * Where the program's basis differs from basis (2.4) for M. It looks at the first call that sent
 * the right number of rows, so that a small example the program tried first is passed over.
 */
function firstDifference(reductions: readonly Reduction[], round: KnapsackRound): string {
  const own = gameBases(round)[0]!.basis;
  const call = Math.max(0, reductions.findIndex(({ basis }) => basis.length === own.length));
  const { basis } = reductions[call]!;
  if (basis.length !== own.length) {
    return `Call ${call + 1} of oracle.reduce sent ${basis.length} rows, but basis (2.4) for ${WEIGHTS} weights has ${own.length}.`;
  }
  for (let r = 0; r < own.length; r += 1) {
    for (let c = 0; c < own.length; c += 1) {
      if (basis[r]![c] !== own[r]![c]) {
        return `In call ${call + 1} of oracle.reduce, row ${r + 1}, number ${c + 1} is ${basis[r]![c]}, but basis (2.4) has ${own[r]![c]} there.`;
      }
    }
  }
  return 'That basis is basis (2.4).';
}

/** Say what happened in plain words, naming the first thing that went wrong. */
export function explainBits(
  result: KnapsackEvaluation,
  round: KnapsackRound,
  reductions: readonly Reduction[],
): { readonly title: string; readonly detail: string } {
  const M = round.ciphertext;
  if (!result.fromReducedBasis && !result.reducedTheBasis) {
    return {
      title: "This game's basis was never reduced",
      detail: reductions.length === 0
        ? 'Your program did not call oracle.reduce. Build basis (2.4) from the public weights and M, and reduce it. This game counts only bits that a row of the reduced basis gives, because it measures the lattice attack.'
        : `No call to oracle.reduce used basis (2.4) of this game, for M or for sum(a) - M. ${firstDifference(reductions, round)} This game needs exactly basis (2.4), with the same signs and the same order of rows.`,
    };
  }
  if (!result.reencrypts) {
    return {
      title: 'These bits do not encrypt to the ciphertext',
      detail: `The weights where your bits are 1 add up to ${result.sum}, but the ciphertext M is ${M}.`,
    };
  }
  if (!result.fromReducedBasis) {
    return {
      title: 'These bits did not come out of the reduced basis',
      detail: `They encrypt to M, but no row that oracle.reduce returned for basis (2.4) of this game gives them. A row gives bits when only one number other than 0 appears among its first ${WEIGHTS} numbers: then 0 means bit 0, and the other number means bit 1. For the basis with sum(a) - M, flip every bit.`,
    };
  }
  const where = result.target === 'M'
    ? `Row ${result.row! + 1} of the reduced basis for M gives these bits`
    : `Row ${result.row! + 1} of the reduced basis for sum(a) - M gives these bits after every bit is flipped`;
  return {
    title: 'Message bits recovered from public data alone',
    detail: `${where}, and they encrypt to M = ${M}. This key encrypts no other message of ${WEIGHTS} bits to M, so these are the bits that were sent.`,
  };
}

const SHAPE = `a list of ${WEIGHTS} bits, each 0 or 1, for example [0, 1, 1, 0, 1, 0, 0, 1, 0, 1]`;

/** Check the shape of the answer. A wrong shape ends the game as an error, never as a loss. */
export function readBits(raw: unknown): number[] {
  if (typeof raw === 'string') {
    throw new Error(`recover(oracle) must return ${SHAPE}, not text. To turn text such as "0110100101" into a list, write [int(c) for c in text].`);
  }
  if (!Array.isArray(raw)) throw new Error(`recover(oracle) must return ${SHAPE}.`);
  if (raw.length !== WEIGHTS) throw new Error(`recover(oracle) must return ${SHAPE}. Your list has ${raw.length} items.`);
  const wrong = raw.findIndex((value) => value !== 0 && value !== 1);
  if (wrong >= 0) throw new Error(`recover(oracle) must return ${SHAPE}. The item at index ${wrong} is not 0 or 1.`);
  return raw.map((value: number) => value + 0);
}

const BASIS_EXAMPLE = 'for example [[1, 0, -5], [0, 1, -7], [0, 0, 12]]';
const SCREEN = 2n ** 53n - 1n;

/** Check a basis for oracle.reduce. Every refusal ends the game as an error. */
export function readBasis(raw: unknown): number[][] {
  if (!Array.isArray(raw) || !raw.every((row) => Array.isArray(row))) {
    throw new Error(`oracle.reduce(basis) needs a basis: a list of rows, each a list of whole numbers, ${BASIS_EXAMPLE}.`);
  }
  const rows = raw as unknown[][];
  if (rows.length < 2 || rows.length > MAX_ROWS) {
    throw new Error(`oracle.reduce takes from 2 to ${MAX_ROWS} rows, but your basis has ${rows.length}.`);
  }
  let largest = 0n;
  for (const [r, row] of rows.entries()) {
    if (row.length !== rows.length) {
      throw new Error(`The basis must be square: ${rows.length} rows of ${rows.length} numbers each. Row ${r + 1} has ${row.length} numbers.`);
    }
    for (const [c, value] of row.entries()) {
      if (typeof value !== 'number' || !Number.isSafeInteger(value)) {
        throw new Error(`Row ${r + 1}, number ${c + 1} of your basis is not a whole number.`);
      }
      const size = BigInt(Math.abs(value));
      if (size > largest) largest = size;
    }
  }
  if (BigInt(rows.length) * largest * largest > SCREEN) {
    throw new Error(`oracle.reduce refuses this basis: the number of rows times the square of the largest number must be at most 2^53 - 1, so that the squared length of every row is exact. Your largest number is ${largest}.`);
  }
  return rows.map((row) => (row as number[]).map((value) => value + 0));
}

/** oracle.reduce: this lab's LLL with the delta of Exhibit 6, checked in exact integer arithmetic. */
export function reduceBasis(basis: readonly (readonly number[])[]): number[][] {
  let reduction: ReturnType<typeof lllReduce>;
  try {
    reduction = lllReduce(basis.map((row) => row.slice()), REDUCE_DELTA);
  } catch (error) {
    const message = error instanceof Error ? error.message : String(error);
    if (/linearly independent/.test(message)) {
      throw new Error('oracle.reduce: the rows of your basis are not linearly independent. One row is a combination of the others, so they do not form a basis.');
    }
    if (/did not converge/.test(message)) {
      throw new Error("oracle.reduce stopped: this lab's LLL did not finish within 20,000 rounds.");
    }
    throw error;
  }
  if (!verifyExactLatticeTransform(basis, reduction.reducedBasis, reduction.transform)) {
    throw new Error('oracle.reduce could not confirm this reduction in exact integer arithmetic, because some numbers grew beyond 2^53 during the work. It returns nothing.');
  }
  return reduction.reducedBasis.map((row) => row.slice());
}

export interface KnapsackOptions {
  /** A fixed game for tests. Real games always draw a new one. */
  readonly round?: KnapsackRound;
}

/** `oracle.info()` arrives as an empty list. */
const isEmpty = (argument: unknown): boolean => Array.isArray(argument) && argument.length === 0;

/** One fresh game for the browser Challenge. */
export function createKnapsackChallenge(options: KnapsackOptions = {}): StudentGame<number[]> {
  const round = options.round ?? drawRound();
  const info: WireValue = {
    weights: round.keyPair.publicWeights.map((weight) => Number(weight)),
    ciphertext: Number(round.ciphertext),
  };
  let infoCalls = 0;
  let reduceCalls = 0;
  return createBudgetedGame<number[]>({
    budget: 0,
    // Each method keeps its own limit below. The failing call is at most call number 11.
    publicLimit: INFO_LIMIT + REDUCE_LIMIT + 1,
    methods: {
      info: {
        counted: false,
        run(argument: unknown): WireValue {
          infoCalls += 1;
          if (infoCalls > INFO_LIMIT) throw new Error(`This game allows at most ${INFO_LIMIT} calls to oracle.info().`);
          if (!isEmpty(argument)) throw new Error('Call oracle.info() with nothing between the parentheses.');
          return info;
        },
      },
      reduce: {
        counted: false,
        run(argument: unknown): WireValue {
          reduceCalls += 1;
          if (reduceCalls > REDUCE_LIMIT) {
            throw new Error(`This game allows at most ${REDUCE_LIMIT} calls to oracle.reduce: one for M and one for sum(a) - M.`);
          }
          return reduceBasis(readBasis(argument));
        },
      },
    },
    parseResult: readBits,
    judge(bits: number[], log: readonly KitLogEntry[]): KitJudgement {
      const reductions: Reduction[] = log
        .filter((entry) => entry.method === 'reduce')
        .map((entry) => ({ basis: entry.input as number[][], reduced: entry.output as number[][] }));
      const result = evaluateBits(bits, round, reductions);
      return {
        won: result.won,
        ...explainBits(result, round, reductions),
        record: {
          exercise: 'knapsack-bits',
          public_weights: round.keyPair.publicWeights.map((weight) => Number(weight)),
          ciphertext: Number(round.ciphertext),
          returned_bits: [...bits],
          ciphertext_of_returned_bits: Number(result.sum),
          sent_bits: [...round.bits],
          reduce_calls: reductions.length,
          reduced_this_games_basis: result.reducedTheBasis,
          encrypts_to_the_ciphertext: result.reencrypts,
          from_the_reduced_basis: result.fromReducedBasis,
          basis_with_the_bits: result.target,
          row_with_the_bits: result.row === null ? null : result.row + 1,
        },
      };
    },
  });
}
