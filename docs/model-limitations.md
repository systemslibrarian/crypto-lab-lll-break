# Model Limitations: What This Toy Models vs. Omits

**Read this before teaching with the demo.** crypto-lab-lll-break is built to teach
the *shape* of LLL/BKZ reduction and the primal LWE attack. It performs **genuine**
lattice reduction and **genuine** short-vector recovery on small instances, but it
is deliberately simplified and is **not** production cryptanalysis. Nothing in this
demo shows that LLL or BKZ breaks real Kyber.

The single most important honesty point: the brute-force fallback in Exhibit 4 is
an **exhaustive search over a tiny secret space**, not a lattice break. It must
never be counted as one. The UI labels it "Teaching baseline" precisely so this
distinction is impossible to miss.

---

## LLL (`src/lll.ts`, `src/lattice.ts`)

**What it models faithfully:**

- Real size reduction: `b_k <- b_k - round(mu[k][j]) * b_j` until `|mu[k][j]| <= 1/2`.
- The real Lovasz condition: `delta * ||b*_{k-1}||^2 <= ||b*_k + mu * b*_{k-1}||^2`,
  with swap-on-failure / advance-on-success, default `delta = 0.75`.
- A complete, inspectable step trace (size-reduce / swap / advance / done) with
  before/after basis, GSO, and `mu` at every step.
- A running **unimodular transform `U`** with `reducedBasis = U * original` and
  `det(U) = +-1`, plus live determinant before/after, making the "same lattice"
  invariant visible on the teaching examples. A unimodular basis change preserves the absolute determinant exactly in the mathematics. The displayed determinant uses floating-point elimination and rounding, which can lose precision for large coefficients or dimensions.
- Orthogonality-defect tracking so basis-quality improvement is visible.

**What it omits or simplifies:**

- Floating-point engineering. GSO and `mu` are plain JavaScript doubles; there is
  no use of the careful FP / exact-arithmetic strategies (e.g. `fplll`'s
  proved/heuristic variants) that real implementations need for stability at
  scale. A hard operation cap (`maxOps = 20000`) guards against pathological runs.
- Scale. It is meant for 2-3 dimensional teaching bases, not the hundreds of
  dimensions of real instances.
- Deep LLL, segment/recursive LLL, and other performance variants.

---

## BKZ (`src/bkz.ts`)

**What it models faithfully:**

- **LLL preprocessing** before and between tours.
- **Exact enumeration of each unprojected block span** (`enumerateSVP`), restricted
  to blocks of size up to 8 (the demo's `beta` slider goes 2-8). This is exact for
  that standalone span, not the projected local lattice used by textbook BKZ.
- **Lattice-preserving insert-and-reduce**: the enumerated short vector is added
  as an extra generator and the `(block+1)` set is LLL-reduced, dropping the
  resulting zero vector. This preserves the block lattice exactly (unlike the
  naive "overwrite `b_0`" shortcut, which is only valid when the short vector's
  coefficient on `b_0` is `+-1`).
- **Tours** across all block positions, **convergence detection** (stop when a
  tour makes no improvement), and per-tour / per-block improvement logging.

**What it omits or simplifies:**

- **Projected-block handling.** Real BKZ enumerates in the lattice *projected*
  orthogonally to the preceding basis vectors; this toy enumerates each block as a
  standalone sublattice. This is the most significant theoretical simplification.
- **Pruning.** No (extreme) pruning of the enumeration tree; the demo does plain
  exhaustive enumeration, which is why blocks must stay tiny.
- **BKZ 2.0 machinery.** There is no recursive preprocessing, optimized
  enumeration radius, or early-abort strategy.
- **Floating-point / precision engineering** for enumeration radii and GSO.
- **Progressive BKZ and modern variants** (BKZ 2.0, self-dual BKZ, G6K-style
  sieving, etc.).
- **Real cost models.** Tours are capped at 20; there is no realistic
  time/memory accounting. Exhibit 5's `cost ~ 2^(0.292*beta)` is rule-of-thumb
  intuition, not a calibrated estimate.

**Consequence:** the demo teaches *how BKZ reasons* (reduce, enumerate a block,
reinsert, repeat, converge), not how to mount a real attack.

---

## The LWE Attack (Exhibit 4, `src/bkz.ts`)

**What it models faithfully:**

- The **textbook primal (Kannan) embedding**, rows `[I | A^T | 0]`,
  `[0 | qI | 0]`, `[0 | b | 1]`, so the short vector is `(-s, e, +-1)`
  (see the long comment on `buildLWELattice`).
- A **genuine reduction attack**: it builds the embedding, runs LLL or toy BKZ
  on it, and reads `s` off the embedding-shaped reduced vector
  (`recoverFromShortVector`: last coordinate `+-1`, secret is the first `n`
  coordinates negated by the embedding sign).
- Honest instance generation (`generateLWE`): secret entries drawn uniformly from
  `{0..4}`, `m = n + 4` samples, errors obtained by rounding a normal draw with scale `sigma` to an integer. The scale belongs to the continuous draw. ML-KEM uses centered-binomial sampling. [FIPS 203, Algorithm 8](https://doi.org/10.6028/NIST.FIPS.203)
- A norm-gap meter comparing the shortest vector found against the estimated
  target norm `sqrt(6n + m*sigma^2 + 1)` (the `6n` reflects `E[s_i^2] = 6` for a
  uniform `{0..4}` secret).
- Strict separation of "Lattice attack result" from "Teaching baseline" in the
  output and the meter coloring.

**What it omits or simplifies — and what the fallback is NOT:**

- **The brute-force fallback is exhaustive search, not a lattice break.**
  `bruteForceRecover` enumerates every candidate in `{0..4}^n` (only when
  `n <= 8`) and accepts one whose residual looks like genuine LWE noise. It only
  works because the toy secret space is microscopic. The UI explicitly prints
  "do NOT count baseline recovery as a lattice break."
- **Small dimensions only.** `attackLWE` refuses `n >= 20`; enumeration and brute
  force are gated at block/secret size 8. Real LWE lives far beyond this.
- **No real cost or success-probability modeling**, no parameter-driven failure
  analysis beyond the visible norm gap.
- **One attack family only.** It does not comprehensively model dual, decoding,
  hybrid, or small-secret attacks. The 2015 Albrecht-Player-Scott paper is kept
  for historical taxonomy and carries an explicit update warning against using it
  as a current cost reference; current figures require a pinned maintained-estimator
  revision.
- **The Kyber-512 button shows a historical illustration.** Each of the two ring elements in a vector has 256 coefficients, for 512 coordinates in total. The ring dimension and the flattened vector dimension are different quantities. The matching-sample teaching embedding is roughly 1025-dimensional. The button separately labels FIPS 203 ML-KEM parameters and Kyber v3.02 Table 4's historical beta=406 / 118-bit figures. It does not run a reduction or estimate the security of standardized ML-KEM.

**Do not claim:** that LLL or this toy BKZ breaks real Kyber/ML-KEM, or any
real-world parameter set. The demo's own README and guardrails say the same.

---

## Shamir's Attack (Exhibit 7, `src/shamir.ts`)

**Modeled**
- Shamir's 1984 algorithm on the basic, unpermuted, single-iteration
  Merkle-Hellman scheme: the trapdoor-pair definition, the sawtooth curves, the
  accumulation-point window for the first `l` curves, the abort rule at `k`
  points, the linear pieces inside each accumulation interval, and the smallest
  fraction `W/M` inside each piece. All in exact integer and rational arithmetic.
- The window used is a rigorous necessary condition for every trapdoor pair, so
  the pair returned is the trapdoor pair with the smallest modulus, which a
  separate brute force (`scripts/shamir-kat.py`) confirms on the pinned keys.

**Simplified or replaced**
- Part 1 does **not** run Lenstra's fixed-dimension integer programming
  algorithm. It scans every `p` in `[0, a_1)`, which is exponential in the size
  of `a_1` and is refused above `2^24`. The page's running time therefore says
  nothing about the real attack's cost.
- The permuted-order variant and multi-iteration Merkle-Hellman are not run.
- `l` is offered from 2 to 6 and `k` as 100 or 1000. Shamir's `l = 4` guidance is
  for `n = 100`; at toy sizes the window is wider, so more curves or a larger `k`
  can be needed.

**Consequence.** Exhibit 7 shows *what* Shamir's attack computes and *why* any
trapdoor pair decrypts everything; it is not a benchmark of the attack.

## Further Reading — A Tiered Path

Read top to bottom; each tier assumes the previous one. One sentence per item says
why it is worth reading.

**Tier 1 — Intuitive lattices and LLL**

- Regev's lecture notes / many "Intro to Lattices" course pages — the gentlest way
  to build the geometric picture (bases, determinant, fundamental cell) this demo
  draws.
- Lenstra, Lenstra & Lovasz, *Factoring polynomials with rational coefficients*
  (1982) — the original LLL paper; worth skimming to see size reduction and the
  Lovasz condition exactly as Exhibits 2-3 implement them.
- Galbraith, *Mathematics of Public Key Cryptography*, lattice chapters — a clear,
  modern textbook treatment of LLL and reduced bases with worked examples.

**Tier 2 — Regev-style LWE background**

- Regev, *On lattices, learning with errors, random linear codes, and
  cryptography* (2005/2009) — the paper that defines LWE and its hardness; read it
  to understand what `b = A*s + e (mod q)` is and why it is hard.
- Peikert, *A Decade of Lattice Cryptography* — a survey tying LWE to real schemes;
  good for seeing where ML-KEM/Kyber fits.

**Tier 3 — Kannan embedding and primal attacks**

- Kannan, *Minkowski's convex body theorem and integer programming* (1987) — the
  source of the embedding technique Exhibit 4 uses to turn LWE into an SVP
  instance.
- Albrecht & Ducas, *Lattice Attacks on NTRU and LWE: A History of Refinements*
  — explains the primal (uSVP) and dual attacks and why `(-s, e, 1)` being short is
  the whole game.

**Tier 4 — BKZ, root-Hermite factor, estimators, and libraries**

- Chen & Nguyen, *BKZ 2.0: Better Lattice Security Estimates* — the reference for
  projected blocks, pruning, recursive preprocessing, optimized radii and early
  abort, i.e. exactly what this toy omits. Its high-dimensional beta>=50 simulations
  do not calibrate this beta=2-8 browser toy.
- Albrecht, Player & Scott, *On the concrete hardness of Learning with Errors*
  — historical attack taxonomy, with an explicit 2019 warning that it is not a
  current cost reference. Use a pinned revision of the maintained
  `lattice-estimator`, not Exhibit 5, for current numeric work.
- **fplll** — a production floating-point LLL/BKZ library; shows what real
  reduction (with proper FP and pruning) actually requires.
- **G6K (General Sieve Kernel)** — state-of-the-art lattice sieving used in record
  SVP/LWE challenge solves; illustrates how modern attacks really scale.

This demo is a teaching scaffold that points at these tools; it does not replace
them.
