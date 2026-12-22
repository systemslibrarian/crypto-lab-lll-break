/**
 * One deliberate mistake per entry, in the code that decides who wins the Challenge.
 * check-challenge-mutations.mjs applies them one at a time and requires the named test to fail.
 */
export const sourceFile = 'src/challenge/knapsack-bits.ts';
export const testFile = 'src/challenge/knapsack-bits.test.ts';

const contract = 'pins the sizes, the limits and what info() discloses';
const fixture = 'reproduces the published Merkle-Hellman example and the exact LLL fixture';
const decisions = 'gives every decision in the fixture the expected result, title and explanation';
const newGame = 'draws a new key and a new message for every game';
const browser = 'draws from the browser, not from the seeded stream of Reproducible Labs';
const redraw = 'draws the message again when it is all 0 or all 1';
const conditions = 'needs bits that encrypt to M and that come out of a reduced basis of this game, each on its own';
const words = 'names the first thing that went wrong in plain words';
const answers = 'refuses answers of the wrong shape with the words in the fixture';
const bases = 'checks every basis before it reduces it, with the words in the fixture';
const unfinished = 'explains a reduction that does not finish';
const misuse = 'stops the game on an argument to info(), too many calls or a call after an error';
const record = 'records the public values, the answer and each condition with the result';

const won = 'won: reencrypts && fromReducedBasis,';
const info = '    weights: round.keyPair.publicWeights.map((weight) => Number(weight)),\n    ciphertext: Number(round.ciphertext),\n  };';

export const mutations = [
  // The two win conditions, each removed or loosened on its own.
  { name: 'any bits encrypt to M', owner: conditions,
    before: 'const reencrypts = verifyCandidate(publicWeights, round.ciphertext, bits);',
    after: 'const reencrypts = true;' },
  { name: 'any reduced basis counts, not only basis (2.4) of this game', owner: conditions,
    before: '      if (!sameMatrix(call.basis, own.basis)) continue;\n',
    after: '' },
  { name: 'the bits of the sum(a) - M basis are not flipped', owner: conditions,
    before: "const candidate = own.target === 'M' ? read.bits : read.bits.map((bit) => 1 - bit);",
    after: 'const candidate = read.bits;' },
  { name: 'any row is read as bits, not only rows of 0 and one value', owner: conditions,
    before: 'const read = readCandidateBits(reducedRow, WEIGHTS);',
    after: 'const read = { bits: reducedRow.slice(0, WEIGHTS).map((value) => (value === 0 ? 0 : 1)) };' },
  { name: 'encryption is dropped from the win', owner: conditions,
    before: won, after: 'won: fromReducedBasis,' },
  { name: 'the reduced basis is dropped from the win', owner: conditions,
    before: won, after: 'won: reencrypts,' },
  { name: 'every game counts as reduced', owner: conditions,
    before: 'let reducedTheBasis = false;', after: 'let reducedTheBasis = true;' },
  { name: 'the target of pass 2 is sum(a) + M', owner: fixture,
    before: 'lagariasOdlyzkoBasis(publicWeights, sumOf(publicWeights) - round.ciphertext)',
    after: 'lagariasOdlyzkoBasis(publicWeights, sumOf(publicWeights) + round.ciphertext)' },
  { name: 'the judge swaps what was sent and what came back', owner: decisions,
    before: '({ basis: entry.input as number[][], reduced: entry.output as number[][] })',
    after: '({ basis: entry.output as number[][], reduced: entry.input as number[][] })' },

  { name: 'only the basis for M counts, not the one for sum(a) - M', owner: conditions,
    before: "    { target: 'sum(a) - M', basis: lagariasOdlyzkoBasis(publicWeights, sumOf(publicWeights) - round.ciphertext) },\n", after: '' },
  { name: 'the last row with the bits is named, not the first', owner: decisions,
    before: '      if (row !== null) continue;\n', after: '' },

  // The words the student reads.
  { name: 'another title for a basis that was never reduced', owner: words,
    before: 'title: "This game\'s basis was never reduced",', after: "title: 'The lattice was never used'," },
  { name: 'wrong bits read out of no row are explained as a missing row', owner: words,
    before: '  if (!result.reencrypts) {', after: '  if (!result.reencrypts && result.fromReducedBasis) {' },
  { name: 'the first difference counts rows and numbers from 0', owner: words,
    before: 'row ${r + 1}, number ${c + 1} is', after: 'row ${r}, number ${c} is' },
  { name: 'a basis with too few rows is compared row by row', owner: words,
    before: 'if (basis.length !== own.length) {', after: 'if (false) {' },
  { name: 'a small example tried first is compared with basis (2.4)', owner: words,
    before: 'Math.max(0, reductions.findIndex(({ basis }) => basis.length === own.length))', after: '0' },
  { name: 'the winning row is counted from 0', owner: words,
    before: '`Row ${result.row! + 1} of the reduced basis for M gives these bits`',
    after: '`Row ${result.row!} of the reduced basis for M gives these bits`' },
  { name: 'the sum of the returned bits is the ciphertext', owner: words,
    before: 'sum: encryptBits(publicWeights, bits),', after: 'sum: round.ciphertext,' },

  // The shape of the answer.
  { name: 'text is not named as text', owner: answers,
    before: "if (typeof raw === 'string') {", after: 'if (false) {' },
  { name: 'a longer list is accepted', owner: answers,
    before: 'if (raw.length !== WEIGHTS)', after: 'if (raw.length < WEIGHTS)' },
  { name: 'any number counts as a bit', owner: answers,
    before: 'const wrong = raw.findIndex((value) => value !== 0 && value !== 1);',
    after: "const wrong = raw.findIndex((value) => typeof value !== 'number');" },
  { name: 'minus zero stays minus zero', owner: answers,
    before: 'return raw.map((value: number) => value + 0);', after: 'return raw as number[];' },

  // The limits of oracle.reduce.
  { name: 'a basis that is not a list of rows gets other words', owner: bases,
    before: 'if (!Array.isArray(raw) || !raw.every((row) => Array.isArray(row))) {', after: 'if (!Array.isArray(raw)) {' },
  { name: 'a basis of one row is accepted', owner: bases,
    before: 'if (rows.length < 2 || rows.length > MAX_ROWS) {', after: 'if (rows.length < 1 || rows.length > MAX_ROWS) {' },
  { name: 'the screen does not see negative numbers', owner: bases,
    before: 'BigInt(Math.abs(value))', after: 'BigInt(value)' },
  { name: 'minus zero in a basis stays minus zero', owner: bases,
    before: 'return rows.map((row) => (row as number[]).map((value) => value + 0));', after: 'return rows as number[][];' },
  { name: 'a reduction that does not finish gets the words of the reducer', owner: unfinished,
    before: 'if (/did not converge/.test(message)) {', after: 'if (/never/.test(message)) {' },
  { name: 'a basis may have 12 rows', owner: bases,
    before: 'if (rows.length < 2 || rows.length > MAX_ROWS) {', after: 'if (rows.length < 2 || rows.length > MAX_ROWS + 1) {' },
  { name: 'a short row is not refused', owner: bases,
    before: 'if (row.length !== rows.length) {', after: 'if (row.length > rows.length) {' },
  { name: 'fractions are accepted', owner: bases,
    before: "if (typeof value !== 'number' || !Number.isSafeInteger(value)) {", after: "if (typeof value !== 'number') {" },
  { name: 'the screen forgets the number of rows', owner: bases,
    before: 'if (BigInt(rows.length) * largest * largest > SCREEN) {', after: 'if (largest * largest > SCREEN) {' },
  { name: 'the screen allows 2^54', owner: bases,
    before: 'const SCREEN = 2n ** 53n - 1n;', after: 'const SCREEN = 2n ** 54n;' },
  { name: 'dependent rows get the words of the reducer', owner: bases,
    before: 'if (/linearly independent/.test(message)) {', after: 'if (/never/.test(message)) {' },
  { name: 'the exact check of the reduction is skipped', owner: bases,
    before: 'if (!verifyExactLatticeTransform(basis, reduction.reducedBasis, reduction.transform)) {', after: 'if (false) {' },
  { name: 'oracle.reduce uses the default delta 0.75', owner: fixture,
    before: 'lllReduce(basis.map((row) => row.slice()), REDUCE_DELTA)', after: 'lllReduce(basis.map((row) => row.slice()))' },

  // Calls and arguments.
  { name: 'a ninth info() call is allowed', owner: misuse,
    before: 'if (infoCalls > INFO_LIMIT)', after: 'if (infoCalls > INFO_LIMIT + 1)' },
  { name: 'a third reduce call is allowed', owner: misuse,
    before: 'if (reduceCalls > REDUCE_LIMIT) {', after: 'if (reduceCalls > REDUCE_LIMIT + 1) {' },
  { name: 'the allowed calls do not all fit into one game', owner: misuse,
    before: 'publicLimit: INFO_LIMIT + REDUCE_LIMIT + 1,', after: 'publicLimit: INFO_LIMIT + REDUCE_LIMIT - 1,' },
  { name: 'info() accepts an argument', owner: misuse,
    before: "if (!isEmpty(argument)) throw", after: "if (false && !isEmpty(argument)) throw" },
  { name: 'info(None) counts as no argument', owner: misuse,
    before: 'const isEmpty = (argument: unknown): boolean => Array.isArray(argument) && argument.length === 0;',
    after: 'const isEmpty = (argument: unknown): boolean => argument === null || (Array.isArray(argument) && argument.length === 0);' },

  // The constants and what info() discloses.
  { name: 'more free info() calls than the card says', owner: contract,
    before: 'export const INFO_LIMIT = 8;', after: 'export const INFO_LIMIT = 9;' },
  { name: 'more reduce calls than the card says', owner: contract,
    before: 'export const REDUCE_LIMIT = 2;', after: 'export const REDUCE_LIMIT = 3;' },
  { name: 'bases may be larger than basis (2.4)', owner: contract,
    before: 'export const MAX_ROWS = WEIGHTS + 1;', after: 'export const MAX_ROWS = WEIGHTS + 2;' },
  { name: 'another LLL constant than Exhibit 6', owner: contract,
    before: 'export const REDUCE_DELTA = 0.99;', after: 'export const REDUCE_DELTA = 0.75;' },
  { name: 'another private-weight scale', owner: contract,
    before: 'export const SCALE_BITS = 6;', after: 'export const SCALE_BITS = 7;' },
  { name: 'info() also gives the modulus', owner: contract,
    before: info, after: info.replace('\n  };', '\n    modulus: Number(round.keyPair.privateKey.modulus),\n  };') },
  { name: 'info() gives the complement target as the ciphertext', owner: contract,
    before: info, after: info.replace('ciphertext: Number(round.ciphertext)', 'ciphertext: Number(sumOf(round.keyPair.publicWeights) - round.ciphertext)') },

  // What every game draws at random.
  { name: 'every game in the browser reuses the first key', owner: newGame,
    before: 'export function createKnapsackChallenge(options: KnapsackOptions = {}): StudentGame<number[]> {\n  const round = options.round ?? drawRound();',
    after: 'let fixedRound: KnapsackRound | undefined;\nexport function createKnapsackChallenge(options: KnapsackOptions = {}): StudentGame<number[]> {\n  const round = options.round ?? (fixedRound ??= drawRound());' },
  { name: 'every message is the same', owner: newGame,
    before: 'bits = Array.from({ length: WEIGHTS }, () => next() & 1);',
    after: 'bits = Array.from({ length: WEIGHTS }, (_, i) => (next() & 0) + (i % 2));' },
  { name: 'the key comes from the seeded stream of the page', owner: browser,
    before: 'const keyPair = generateKeyPair(WEIGHTS, SCALE_BITS, next);', after: 'const keyPair = generateKeyPair(WEIGHTS, SCALE_BITS);' },
  { name: 'an all-zero message is kept', owner: redraw,
    before: '} while (bits.every((bit) => bit === 0) || bits.every((bit) => bit === 1));', after: '} while (bits.every((bit) => bit === 1));' },
  { name: 'an all-one message is kept', owner: redraw,
    before: '} while (bits.every((bit) => bit === 0) || bits.every((bit) => bit === 1));', after: '} while (bits.every((bit) => bit === 0));' },

  // The record of the game.
  { name: 'the record counts every oracle call as a reduction', owner: record,
    before: ".filter((entry) => entry.method === 'reduce')", after: '' },
  { name: 'the record counts rows from 0', owner: record,
    before: 'row_with_the_bits: result.row === null ? null : result.row + 1,', after: 'row_with_the_bits: result.row,' },
  { name: 'the record names a basis when there is none', owner: record,
    before: 'basis_with_the_bits: result.target,', after: "basis_with_the_bits: result.target ?? 'M'," },
];
