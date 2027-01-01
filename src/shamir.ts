/**
 * Exhibit 7 — Shamir's attack on the basic Merkle-Hellman cryptosystem: recover A trapdoor
 * from the PUBLIC KEY alone, then decrypt every ciphertext with it.
 *
 * Source: A. Shamir, "A Polynomial-Time Algorithm for Breaking the Basic Merkle-Hellman
 * Cryptosystem", IEEE Transactions on Information Theory IT-30(5), September 1984,
 * pp. 699-704 (presented at Crypto '82 and FOCS 1982). Sections II-III.
 *
 * Shamir's notation, used here: the designer builds a_i = U_0 * a'_i (mod M_0) from a
 * superincreasing a'. A TRAPDOOR PAIR is any pair of natural numbers (W, M) such that
 * W * a_i (mod M) is superincreasing and its sum is smaller than M. The designer's own pair is
 * (W_0, M_0) with W_0 = U_0^-1 (mod M_0); in Exhibit 6's notation that is (w^-1, m). The
 * attack finds SOME trapdoor pair, "not guaranteed to find the original modulus and
 * multiplier" (Section III), and any trapdoor pair decrypts every ciphertext in linear time.
 *
 * The two parts, as the paper lays them out:
 *
 *   Part 1 (accumulation points). Divide by M and look at V = W/M. The i-th "sawtooth" is
 *   V*a_i (mod 1), whose minima sit at q/a_i. A trapdoor's V must lie just to the right of a
 *   minimum of EVERY curve at once, so the minima of the first l curves must cluster: integers
 *   p, q_2, ..., q_l with p*a_i - q_i*a_1 inside a small window. Shamir finds every such p with
 *   Lenstra's fixed-dimension integer programming algorithm and binary search on p, and aborts
 *   when there are k or more of them (his example: k = 100).
 *
 *   Part 2 (subintervals). Inside [p/a_1, (p+1)/a_1) every curve is piecewise linear. Between
 *   consecutive discontinuities each curve is V*a_i - r_i, so "superincreasing, sum < 1" is a
 *   set of linear inequalities in V whose solution is an open subinterval. Any fraction W/M in
 *   a non-empty subinterval is a trapdoor pair; Shamir takes the smallest M and W with a
 *   Diophantine approximation algorithm.
 *
 * p = 0 is scanned too. It always passes (every j = 0), and the paper's range starts at 1
 * because its p indexes non-trivial minima; keeping it costs one interval in Part 2 and makes
 * the search cover every V, which the smallest-modulus claim below needs.
 *
 * THE ONE SUBSTITUTION, stated plainly and repeated on the page:
 *   Part 1 does NOT run Lenstra's integer programming algorithm. It scans every p in
 *   [0, a_1) and solves the (l-1) one-variable window conditions for each p exactly. That scan
 *   is exponential in the bit length of a_1 — it is affordable only because a toy a_1 is below
 *   SCAN_LIMIT — and it is the part that makes the real attack polynomial. Everything else is
 *   the paper's algorithm: the same window conditions, the same abort rule, the same linear
 *   subintervals, and a continued-fraction search for the smallest W/M inside each one.
 *
 * The window is rigorous, not tuned. For ANY trapdoor pair with n positive superincreasing
 * terms whose sum is below M, term i is below M / 2^(n-i) (each partial sum more than doubles).
 * With V = W/M and p = floor(V*a_1), q_i = floor(V*a_i), that gives
 *
 *     -a_i / 2^(n-1)  <  p*a_i - q_i*a_1  <  a_1 / 2^(n-i)        (open, i = 2..l).
 *
 * So every trapdoor pair's V lies in the interval of a scanned accumulation point, Part 2
 * examines all of them, and the pair returned has the smallest modulus of ANY trapdoor pair —
 * a claim the independent brute force in scripts/shamir-kat.py checks.
 *
 * WHAT THIS IS NOT: not an attack on multi-iteration or permuted Merkle-Hellman (the paper's
 * own limits, Sections I and IV), not a statement about cost at real sizes, and — like
 * Exhibit 6 — nothing here bears on ML-KEM/Kyber or on any lattice standard.
 */

export interface Fraction {
  readonly num: bigint;
  readonly den: bigint;
}

/** Everything Shamir's attacker is given: the public key. No ciphertext, no private value. */
export interface PublicKeyOnly {
  readonly publicWeights: readonly bigint[];
}

export interface ShamirOptions {
  /** l, the number of sawtooth curves superimposed in Part 1. */
  readonly curves: number;
  /** k, Shamir's abort threshold on the number of accumulation points. */
  readonly abortAt: number;
}

export interface AccumulationPoint {
  /** The a_1 minimum p: the candidate interval is [p/a_1, (p+1)/a_1). */
  readonly p: bigint;
  /** j_i = p*a_i - q_i*a_1 for i = 2..l: the in-window value with the smallest q_i. */
  readonly offsets: readonly bigint[];
}

export interface TrapdoorPair {
  /** Shamir's W: the recovered multiplier. */
  readonly multiplier: bigint;
  /** Shamir's M: the recovered modulus. */
  readonly modulus: bigint;
  /** W * a_i mod M — superincreasing, with sum below M. */
  readonly weights: readonly bigint[];
  /** The accumulation point whose interval held it. */
  readonly accumulationPoint: bigint;
  /** The open subinterval of V = W/M it was drawn from. */
  readonly interval: { readonly lo: Fraction; readonly hi: Fraction };
}

export interface ShamirResult {
  readonly outcome: 'recovered' | 'aborted' | 'no-trapdoor' | 'refused';
  readonly curves: number;
  readonly abortAt: number;
  /** How many values of p Part 1 scanned (a_1 of them). */
  readonly scanned: number;
  /**
   * depthCounts[j] = how many p pass the window conditions of curves 2..(j+2), for every
   * depth the scan reached. The counts fall as curves are added: Shamir's point.
   */
  readonly depthCounts: readonly number[];
  /** The accumulation points for the chosen l (all of them, unless the run aborted). */
  readonly accumulationPoints: readonly AccumulationPoint[];
  readonly accumulationPointCount: number;
  readonly subintervalsExamined: number;
  readonly feasibleSubintervals: number;
  readonly trapdoor: TrapdoorPair | null;
  readonly refusal: string | null;
}

/** Part 1 scans p over [0, a_1). Above this the scan is refused, not attempted. */
export const SCAN_LIMIT = 1 << 24;
/** The most curves the page offers; the paper suggests l = 4 at n = 100. */
export const MAX_CURVES = 6;
/** Shamir's example abort threshold, Section III and Section IV ("say, k = 100"). */
export const SHAMIR_ABORT_K = 100;
/** Part 2 work bound: total discontinuity points across all accumulation intervals. */
export const BREAKPOINT_LIMIT = 200_000;

/* ------------------------------------------------------------------------ */
/* Exact rational helpers                                                     */
/* ------------------------------------------------------------------------ */

function gcd(a: bigint, b: bigint): bigint {
  let x = a < 0n ? -a : a;
  let y = b < 0n ? -b : b;
  while (y !== 0n) [x, y] = [y, x % y];
  return x;
}

function frac(num: bigint, den: bigint): Fraction {
  if (den === 0n) throw new Error('zero denominator');
  if (den < 0n) {
    num = -num;
    den = -den;
  }
  const g = gcd(num, den);
  return g > 1n ? { num: num / g, den: den / g } : { num, den };
}

/** Floor division for bigint with a positive divisor. */
function floorDiv(a: bigint, b: bigint): bigint {
  const q = a / b;
  return a % b !== 0n && a < 0n ? q - 1n : q;
}

function cmp(x: Fraction, y: Fraction): number {
  const l = x.num * y.den;
  const r = y.num * x.den;
  return l < r ? -1 : l > r ? 1 : 0;
}

/**
 * The fraction with the smallest denominator strictly inside (lo, hi), 0 <= lo < hi, with
 * hi = null meaning +infinity. Continued-fraction descent (the Stern-Brocot "simplest
 * fraction"): the unique fraction of least denominator in an open interval.
 */
export function simplestFractionBetween(lo: Fraction, hi: Fraction | null): Fraction {
  if (lo.num < 0n) throw new Error('simplestFractionBetween expects lo >= 0');
  if (hi !== null && cmp(lo, hi) >= 0) throw new Error('empty interval');
  const f = floorDiv(lo.num, lo.den);
  const next = f + 1n;
  if (hi === null || next * hi.den < hi.num) return { num: next, den: 1n };
  // f <= lo < hi <= f + 1. Write x = f + 1/y: x in (lo, hi) <=> y in (1/(hi-f), 1/(lo-f)).
  const hiRest = hi.num - f * hi.den; // (hi - f) * hi.den, in (0, hi.den]
  const loRest = lo.num - f * lo.den; // (lo - f) * lo.den, in [0, lo.den)
  const y = simplestFractionBetween(
    frac(hi.den, hiRest),
    loRest === 0n ? null : frac(lo.den, loRest),
  );
  return frac(f * y.num + y.den, y.num);
}

/* ------------------------------------------------------------------------ */
/* Trapdoor pairs                                                             */
/* ------------------------------------------------------------------------ */

/**
 * The definition, checked directly: W*a_i mod M positive, strictly superincreasing, and its sum
 * below M. Returns the transformed weights, or null. Shares nothing with the search below.
 */
export function trapdoorWeights(
  publicWeights: readonly bigint[],
  multiplier: bigint,
  modulus: bigint,
): bigint[] | null {
  if (modulus < 2n || multiplier < 1n || publicWeights.length === 0) return null;
  const out: bigint[] = [];
  let running = 0n;
  for (const a of publicWeights) {
    const t = (multiplier * a) % modulus;
    if (t <= running) return null;
    out.push(t);
    running += t;
  }
  return running < modulus ? out : null;
}

export interface TrapdoorPairDecryption {
  readonly bits: readonly number[];
  /** W * c mod M. */
  readonly transformed: bigint;
  readonly remainder: bigint;
  readonly consistent: boolean;
}

/**
 * Decrypt with ANY trapdoor pair: c' = W*c mod M equals sum(x_i * (W*a_i mod M)) because that
 * sum is below M, and the greedy pass over the superincreasing weights reads the bits off.
 * The same `>=` as Merkle-Hellman (2).
 */
export function decryptWithTrapdoorPair(
  pair: { readonly multiplier: bigint; readonly modulus: bigint; readonly weights: readonly bigint[] },
  ciphertext: bigint,
): TrapdoorPairDecryption {
  const { multiplier, modulus, weights } = pair;
  const transformed = (multiplier * (((ciphertext % modulus) + modulus) % modulus)) % modulus;
  let residue = transformed;
  const bits = new Array<number>(weights.length).fill(0);
  for (let i = weights.length - 1; i >= 0; i -= 1) {
    if (residue >= weights[i]) {
      bits[i] = 1;
      residue -= weights[i];
    }
  }
  return { bits, transformed, remainder: residue, consistent: residue === 0n };
}

export interface EveryMessageCheck {
  readonly tested: number;
  readonly correct: number;
  /** The first message (as a bit string) the pair failed to decrypt, or null. */
  readonly firstFailure: string | null;
}

/** Largest n for which every one of the 2^n messages is encrypted and decrypted. */
export const EVERY_MESSAGE_MAX_BITS = 16;

/**
 * Encrypt EVERY n-bit message under the public key and decrypt it with the trapdoor pair.
 * Affordable because n <= 16. The ciphertexts come from the public weights, never from the
 * pair, so a pair that is not a real trapdoor cannot pass by agreeing with itself.
 */
export function decryptEveryMessage(
  publicWeights: readonly bigint[],
  pair: { readonly multiplier: bigint; readonly modulus: bigint; readonly weights: readonly bigint[] },
): EveryMessageCheck {
  const n = publicWeights.length;
  if (n > EVERY_MESSAGE_MAX_BITS) {
    throw new Error(`Every-message check is refused above ${EVERY_MESSAGE_MAX_BITS} weights (asked for ${n})`);
  }
  const total = 1 << n;
  let correct = 0;
  let firstFailure: string | null = null;
  for (let mask = 0; mask < total; mask += 1) {
    let c = 0n;
    for (let i = 0; i < n; i += 1) if ((mask >> i) & 1) c += publicWeights[i];
    const got = decryptWithTrapdoorPair(pair, c).bits;
    let ok = true;
    for (let i = 0; i < n; i += 1) {
      if (got[i] !== ((mask >> i) & 1)) {
        ok = false;
        break;
      }
    }
    if (ok) correct += 1;
    else if (firstFailure === null) {
      firstFailure = Array.from({ length: n }, (_, i) => String((mask >> i) & 1)).join('');
    }
  }
  return { tested: total, correct, firstFailure };
}

/* ------------------------------------------------------------------------ */
/* Part 1: accumulation points                                                */
/* ------------------------------------------------------------------------ */

/**
 * Does curve i (1-based, i >= 2) have a minimum q/a_i close enough to p/a_1? Exact BigInt form
 * of the window condition, used to re-verify every point the Number scan reports.
 * Returns the in-window offset j = p*a_i - q*a_1 with the smallest q, or null.
 */
export function windowOffset(
  publicWeights: readonly bigint[],
  p: bigint,
  i: number,
): bigint | null {
  const n = publicWeights.length;
  const a1 = publicWeights[0];
  const ai = publicWeights[i - 1];
  const below = 1n << BigInt(n - 1); // j > -a_i / 2^(n-1)
  const above = 1n << BigInt(n - i); // j < a_1 / 2^(n-i)
  // Smallest integer j with j * 2^(n-1) > -a_i is ceil((1 - a_i) / 2^(n-1)).
  const lower = -floorDiv(ai - 1n, below);
  const r = (p * ai) % a1;
  const j = lower + ((((r - lower) % a1) + a1) % a1);
  return j * above < a1 ? j : null;
}

/* ------------------------------------------------------------------------ */
/* Part 2: linear subintervals                                                */
/* ------------------------------------------------------------------------ */

interface Candidate {
  readonly value: Fraction;
  readonly lo: Fraction;
  readonly hi: Fraction;
}

/**
 * All non-empty subintervals of [p/a_1, (p+1)/a_1) on which W*a_i mod M is superincreasing
 * with sum below M, and the simplest fraction inside each. `onBreakpoints` lets the caller
 * enforce the work bound.
 */
function subintervalsFor(
  weights: readonly bigint[],
  p: bigint,
  onBreakpoints: (count: number) => boolean,
): { examined: number; feasible: Candidate[] } | null {
  const n = weights.length;
  const a1 = weights[0];
  const start = frac(p, a1);
  const end = frac(p + 1n, a1);

  // Discontinuities t/a_i strictly inside the interval, for every curve.
  const breaks: Fraction[] = [];
  for (let i = 1; i < n; i += 1) {
    const ai = weights[i];
    for (let t = floorDiv(p * ai, a1) + 1n; t * a1 < (p + 1n) * ai; t += 1n) {
      breaks.push(frac(t, ai));
    }
  }
  if (!onBreakpoints(breaks.length)) return null;
  breaks.sort(cmp);
  const points: Fraction[] = [start];
  for (const b of breaks) if (cmp(b, points[points.length - 1]) > 0) points.push(b);
  if (cmp(end, points[points.length - 1]) > 0) points.push(end);

  const totalA = weights.reduce((s, a) => s + a, 0n);
  const feasible: Candidate[] = [];
  let examined = 0;
  for (let s = 0; s + 1 < points.length; s += 1) {
    examined += 1;
    const u = points[s];
    const v = points[s + 1];
    // r_i = floor(V*a_i) is constant on the open piece; read it at the midpoint.
    const midNum = u.num * v.den + v.num * u.den;
    const midDen = 2n * u.den * v.den;
    const r = weights.map((a) => floorDiv(midNum * a, midDen));

    let lo = u;
    let hi = v;
    let empty = false;
    // First term positive: V*a_1 - r_1 > 0.
    const first = frac(r[0], a1);
    if (cmp(first, lo) > 0) lo = first;
    // Superincreasing: (V*a_i - r_i) > sum_{j<i} (V*a_j - r_j), i.e. V*A > R.
    let prefixA = weights[0];
    let prefixR = r[0];
    for (let i = 1; i < n && !empty; i += 1) {
      const A = weights[i] - prefixA;
      const R = r[i] - prefixR;
      if (A > 0n) {
        const bound = frac(R, A);
        if (cmp(bound, lo) > 0) lo = bound;
      } else if (A < 0n) {
        const bound = frac(R, A);
        if (cmp(bound, hi) < 0) hi = bound;
      } else if (!(R < 0n)) {
        empty = true;
      }
      prefixA += weights[i];
      prefixR += r[i];
    }
    // Sum below M: V*sum(a) - sum(r) < 1.
    const sumBound = frac(1n + prefixR, totalA);
    if (cmp(sumBound, hi) < 0) hi = sumBound;
    if (empty || cmp(lo, hi) >= 0) continue;
    feasible.push({ value: simplestFractionBetween(lo, hi), lo, hi });
  }
  return { examined, feasible };
}

/* ------------------------------------------------------------------------ */
/* The attack. PUBLIC KEY ONLY.                                               */
/* ------------------------------------------------------------------------ */

/**
 * Shamir's attack. Reads exactly one property of its input, the public weights; there is no
 * ciphertext, modulus, multiplier or private sequence for it to reach.
 */
export function shamirAttack(
  key: PublicKeyOnly,
  options: ShamirOptions = { curves: 4, abortAt: SHAMIR_ABORT_K },
): ShamirResult {
  const { publicWeights } = key;
  const { curves, abortAt } = options;
  const n = publicWeights.length;
  const base = {
    curves,
    abortAt,
    scanned: 0,
    depthCounts: [] as number[],
    accumulationPoints: [] as AccumulationPoint[],
    accumulationPointCount: 0,
    subintervalsExamined: 0,
    feasibleSubintervals: 0,
    trapdoor: null,
  };
  const refuse = (refusal: string, extra: Partial<ShamirResult> = {}): ShamirResult => ({
    ...base,
    ...extra,
    outcome: 'refused',
    refusal,
  });

  if (n < 2) return refuse('Need at least two public weights');
  for (let i = 0; i < n; i += 1) {
    if (publicWeights[i] <= 0n) return refuse(`Public weights must be positive; a_${i + 1} = ${publicWeights[i]}`);
  }
  if (!Number.isInteger(curves) || curves < 2 || curves > Math.min(n, MAX_CURVES)) {
    return refuse(`The number of curves l must be an integer in [2, ${Math.min(n, MAX_CURVES)}]; got ${curves}`);
  }
  if (!Number.isInteger(abortAt) || abortAt < 1) {
    return refuse(`The abort threshold k must be a positive integer; got ${abortAt}`);
  }
  const a1 = publicWeights[0];
  if (a1 > BigInt(SCAN_LIMIT)) {
    return refuse(
      `a_1 = ${a1} exceeds this page's Part 1 scan budget of ${SCAN_LIMIT} values of p. ` +
        "Shamir's Part 1 uses Lenstra's integer programming algorithm, which has no such budget; " +
        'this lab scans every p instead, so it refuses rather than pretend.',
    );
  }

  // Part 1, in Number arithmetic under an exactness screen, then re-verified in BigInt.
  const depth = Math.min(n, MAX_CURVES);
  let maxA = 0n;
  for (let i = 0; i < depth; i += 1) if (publicWeights[i] > maxA) maxA = publicWeights[i];
  const exact = BigInt(Number.MAX_SAFE_INTEGER);
  if (a1 * maxA > exact || a1 * (1n << BigInt(n)) > exact || maxA > exact) {
    return refuse('Part 1 values would leave the exact safe-integer range of this scan');
  }
  const A1 = Number(a1);
  const A = publicWeights.slice(0, depth).map(Number);
  const lower = A.map((ai) => Math.ceil((1 - ai) / 2 ** (n - 1)));
  const above = A.map((_, idx) => 2 ** (n - (idx + 1)));
  const depthCounts = new Array<number>(depth - 1).fill(0);
  const found: number[] = [];
  let count = 0;

  for (let p = 0; p < A1; p += 1) {
    let reached = 1;
    for (let idx = 1; idx < depth; idx += 1) {
      const r = (p * A[idx]) % A1;
      const j = lower[idx] + ((r - lower[idx]) % A1);
      if (j * above[idx] >= A1) break;
      reached += 1;
    }
    for (let d = 2; d <= reached; d += 1) depthCounts[d - 2] += 1;
    if (reached >= curves) {
      count += 1;
      if (found.length < abortAt) found.push(p);
    }
  }

  const accumulationPoints: AccumulationPoint[] = [];
  for (const p of found) {
    const offsets: bigint[] = [];
    for (let i = 2; i <= curves; i += 1) {
      const j = windowOffset(publicWeights, BigInt(p), i);
      if (j === null) {
        return refuse(`Exact postcheck failed: p = ${p} does not satisfy curve ${i}'s window in BigInt`);
      }
      offsets.push(j);
    }
    accumulationPoints.push({ p: BigInt(p), offsets });
  }
  const part1 = { scanned: A1, depthCounts, accumulationPoints, accumulationPointCount: count };

  if (count >= abortAt) {
    return {
      ...base,
      ...part1,
      outcome: 'aborted',
      refusal: null,
    };
  }

  // Part 2.
  let breakpoints = 0;
  let examined = 0;
  let feasibleCount = 0;
  let best: { value: Fraction; lo: Fraction; hi: Fraction; p: bigint } | null = null;
  for (const point of accumulationPoints) {
    const sub = subintervalsFor(publicWeights, point.p, (c) => {
      breakpoints += c;
      return breakpoints <= BREAKPOINT_LIMIT;
    });
    if (sub === null) {
      return refuse(`Part 2 would examine more than ${BREAKPOINT_LIMIT} discontinuity points`, part1);
    }
    examined += sub.examined;
    feasibleCount += sub.feasible.length;
    for (const c of sub.feasible) {
      if (
        best === null ||
        c.value.den < best.value.den ||
        (c.value.den === best.value.den && c.value.num < best.value.num)
      ) {
        best = { ...c, p: point.p };
      }
    }
  }
  const part2 = { ...part1, subintervalsExamined: examined, feasibleSubintervals: feasibleCount };
  if (best === null) {
    return { ...base, ...part2, outcome: 'no-trapdoor', refusal: null };
  }

  // The definition, checked directly, before anything is reported.
  const weights = trapdoorWeights(publicWeights, best.value.num, best.value.den);
  if (weights === null) {
    return refuse(
      `Exact postcheck failed: (W, M) = (${best.value.num}, ${best.value.den}) does not make the public key superincreasing with sum below M`,
      part2,
    );
  }
  return {
    ...base,
    ...part2,
    outcome: 'recovered',
    refusal: null,
    trapdoor: {
      multiplier: best.value.num,
      modulus: best.value.den,
      weights,
      accumulationPoint: best.p,
      interval: { lo: best.lo, hi: best.hi },
    },
  };
}
