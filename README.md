# crypto-lab-lll-break

## What It Is

This demo shows LLL lattice reduction and toy BKZ reduction on Learning With Errors (LWE) embeddings in the browser. It focuses on the attacker workflow: reduce a basis, search for short vectors, and test whether secret recovery is possible at a chosen parameter set. The core problem illustrated is how SVP-approximation quality affects practical LWE attacks. This is a post-quantum cryptography educational model, not a production cryptanalytic tool and not evidence that LLL breaks real Kyber parameters. A sixth exhibit turns the same reducer on a historical target: a toy Merkle-Hellman trapdoor knapsack, where LLL recovers message bits from public data alone, and where the lesson is why NP-completeness never secured the scheme. A seventh exhibit runs Shamir's 1982 attack on the same scheme: it computes a working trapdoor from the public key alone, decrypts every message with it, and shows that the trapdoor it finds is usually not the designer's. In the **Challenge**, students write that knapsack attack themselves in Python: they build the lattice basis from a fresh toy key, reduce it with this lab's LLL, read the message bits out of a short row, and measure how often it works.

## When to Use It

- Teaching why post-quantum parameters matter in lattice cryptography. This demo makes the relationship between dimension, modulus, noise, and attack feasibility visible.
- Explaining LLL and BKZ mechanics to students or engineers. Step traces and block-improvement logs show what each reduction phase actually changes.
- Comparing toy insecure settings against Kyber-like settings. The same pipeline can be run at small and large parameters to show where attacks stop being effective.
- Demonstrating how primal LWE embeddings are constructed. The matrix and reduction output are shown directly so learners can inspect the attack surface.
- Do NOT use it for real-world security assessment. This browser implementation is intentionally simplified and does not replace specialized lattice estimators or high-performance reduction libraries.

## Live Demo

**[systemslibrarian.github.io/crypto-lab-lll-break](https://systemslibrarian.github.io/crypto-lab-lll-break/)**

The live app lets you step through LLL, inspect Gram-Schmidt/Lovász behavior, generate toy LWE instances, and run LLL/BKZ-based recovery attempts. The LWE exhibits do not perform encryption/decryption; they demonstrate reduction-and-recovery attack dynamics for educational analysis. Exhibits 6 and 7 are the deliberate exceptions: contrasting a legitimate Merkle-Hellman trapdoor decryption with a public-only attack on the same key or ciphertext is the whole point of them. Controls include lattice dimension presets, delta, LWE parameters (`n`, `q`, `sigma`), and BKZ block size (`beta`).

## What Can Go Wrong

- **Under-parameterized LWE** — a small dimension `n`, small modulus `q`, or low noise `sigma` lets LLL/BKZ recover the secret quickly. Security comes from the combination of parameters, not any single knob.
- **Mistaking LLL for the real attack** — LLL only guarantees an exponential approximation factor; real cryptanalysis uses BKZ with a large block size `beta`, and cost is measured with a lattice estimator, not one LLL run.
- **Too little noise** — if the error is tiny relative to `q`, the embedded unique-shortest-vector gap is large and even weak reduction finds the secret.
- **Treating a browser toy as an estimator** — production parameter choices need vetted tooling (the lattice estimator, sieving libraries), not a simplified in-browser reducer.
- **Assuming "post-quantum" means "unbreakable"** — lattice schemes are only as strong as their parameters; the lesson here is that bad parameters fall to ordinary classical reduction.

## Real-World Usage

- **PQC parameter selection** — ML-KEM, ML-DSA, and Falcon parameters are analyzed against an attack portfolio that includes primal, dual, decoding, and hybrid lattice strategies, not a single BKZ number.
- **The lattice estimator** — current numeric work must cite a pinned revision of the maintained estimator. The 2015 Albrecht-Player-Scott paper is useful historical taxonomy, but its own 2019 note warns against treating it as the state of the art.
- **BKZ and SVP records** — progressive BKZ, BKZ 2.0, and lattice sieving (G6K) drive the Darmstadt SVP/LWE challenges that calibrate real-world attack cost.
- **LLL beyond LWE** — Coppersmith's method (RSA small-root and Håstad attacks), knapsack and early lattice-scheme breaks, and integer-relation detection all rely on LLL reduction.

## How to Run Locally

```bash
git clone https://github.com/systemslibrarian/crypto-lab-lll-break
cd crypto-lab-lll-break
npm install
npm run dev
```

## Exhibits and Learning Goals

| Exhibit | Topic | What you should be able to say afterward |
| --- | --- | --- |
| 1 | What Is a Lattice? | Many bases generate the same lattice; the determinant is invariant under unimodular changes. Opens with a plain-language primer (lattice / basis / "many bases, one lattice") before any jargon, and the determinant label carries a hover/click tooltip: "area of one grid cell — it never changes no matter which basis you pick." |
| 2 | Gram-Schmidt | Compute `b*` and `mu`, and evaluate the Lovasz condition from them. |
| 3 | LLL Step-by-Step | Predict size-reduce / swap / advance, and see `reducedBasis = U * original` with `det(U) = +-1` proving the lattice is unchanged. The green (current) basis is animated so you watch the vectors shrink and re-order per step. A `delta` vs `beta` callout links this exhibit's LLL knob to Exhibit 4's BKZ knob. |
| 4 | Break a Toy LWE Instance | Derive why `(-s, e, +-1)` is short in the primal embedding, and recover `s` by genuine reduction — never confusing it with the brute-force baseline. A color-coded block view of the embedding matrix (secret / error-q-ary / embed columns) animates the bottom-row-minus-`sum(s_i·row_i)` cancellation so the short vector visibly emerges; the norm-gap confidence meter carries a "what am I looking at" caption. |
| 5 | Parameter Explorer | Explain why tiny parameters fall to LLL/BKZ while Kyber-like dimensions push the required `beta` (and cost) out of reach. The `n≈50` line and `beta ≈ n/(2·log2(q/sigma))` formula are labelled on-screen as a rough teaching model (not a security estimate — real numbers come from the lattice estimator), with a one-line derivation tooltip for `beta`. |
| 6 | Knapsack Trapdoors and the Limits of Worst-Case Hardness | Build a toy Merkle-Hellman trapdoor knapsack, encrypt with it, decrypt with the trapdoor, then recover the message bits from **public data alone** by handing a Lagarias-Odlyzko lattice to the same LLL engine. Say why "subset sum is NP-complete" never protected it: NP-completeness is about the *hardest* instances, and a cryptosystem is a *distribution*. |
| 7 | Shamir's Attack: A Trapdoor from the Public Key | Recover *a* trapdoor pair `(W*, M*)` from the public weights alone, with Shamir's accumulation points and linear subintervals, then decrypt every one of the `2^n` messages with it. Say why it is usually not the designer's `(w^-1, m)` and why that does not matter, and contrast an attack on the key with Lagarias-Odlyzko's attack on one ciphertext. Part 1's integer programming step is replaced by a labelled exhaustive scan that only toy keys allow. |
| Challenge | Write the Knapsack Attack in Python | Build basis (2.4) from the public weights and the ciphertext of a fresh 10-bit toy key, reduce it with `oracle.reduce` (this lab's LLL), read the message bits out of a reduced row, and explain why the message vector `(x, 0)` is short enough for LLL to find. |

Every canvas carries a persistent legend (red = your input basis, green = current/reduced basis, dashed cyan = Gram-Schmidt directions, dots = lattice points) so the visuals read without reverse-engineering the code.

A **Reproducible Labs** panel adds a seed (deterministic runs), shareable lab links, and named canonical labs; a **Challenges** section offers predict-then-reveal exercises.

## Exhibit 6 in detail: knapsack trapdoors, and what NP-completeness never bought

**Merkle-Hellman is historical and broken. Do not use any of this for anything.**

The exhibit builds a real toy Merkle-Hellman key, encrypts a bit vector under it,
decrypts with the trapdoor, and then attacks the ciphertext with nothing but the
public weights.

### Exactly what the attack does and does not do

- It recovers **message bits** from one ciphertext, in selected toy low-density
  instances.
- It does **not** reconstruct the original private trapdoor or find an equivalent
  decryption pair. The modulus `m`, multiplier `w` and superincreasing sequence
  `a'` remain unknown to this attack.
- It is **not** Shamir's attack. Shamir's attack seeks a usable decryption pair
  `(W*, M*)`, which need not equal the pair used by the encrypter; that is what
  historically broke the basic scheme. Exhibit 6 does not run it;
  [Exhibit 7](#exhibit-7-in-detail-shamirs-attack-on-the-key) does.
  Lagarias and Odlyzko draw that same line themselves, describing their method
  as complementary to attacks "based on recovering trapdoor information".
- **Failure to recover is not a security result.** It is one browser-scale LLL
  run on one toy instance. A failure is reachable and reproducible in the app:
  seed `30`, `n = 16`, `k = 1`, message `0110100101100101`. The trapdoor still
  decrypts that instance perfectly, so what failed is the attack and not the
  scheme. In the fixed seeds 1-80 sweep, 7 fail at `k = 1`, 2 fail at `k = 3`,
  and none fail at `k = 5`. Those are measured counts at one dimension, not a
  threshold or a claim of monotonic behavior for each seed.
- A small experiment **does not establish a density threshold**, and this lab
  does not display one. Even an in-budget `n = 8` instance can fail here: seed
  `10`, `k = 1`, message `00001100` makes the trapdoor decrypt exactly while
  the two-pass public attack finds no candidate. That bounded counterexample
  means this experiment does not isolate either dimension or density as the
  binding cause of success or failure.
- NP-completeness of generic subset sum says nothing about this structured
  distribution. Nothing here establishes or refutes worst-case lattice hardness,
  and nothing here bears on ML-KEM/Kyber or any production parameter set.

### The density convention, stated exactly

```
d = n / log2( max_i a_i )        over the PUBLIC weights
```

That is the convention of Lagarias-Odlyzko (1985, Section 1) and, identically,
Coster et al. (1992, equation 1.2). Lagarias-Odlyzko state `0.645` for their
shortest-vector result; Coster et al. later give `0.9408...` for their modified
embedding. Turning either shortest-vector statement into an attack bound is
**conditional on a shortest-vector oracle**, which LLL is not; the rigorous
Lagarias-Odlyzko result for their actual LLL route is of order `1/n`. Those
theorems sample *independently uniform* weights. Merkle-Hellman's public weights
are instead generated jointly as `w * a' mod m` from one superincreasing `a'`
and shared `w,m`. The figures are quoted as history, not borrowed as authority.

### The embedding

The lattice is the **original Lagarias-Odlyzko Algorithm SV basis (2.4), exactly
as printed** - no scaling constant, no centring:

```
b_1     = (1, 0, ..., 0, -a_1)
...
b_n     = (0, 0, ..., 1, -a_n)
b_{n+1} = (0, 0, ..., 0,  M)
```

This is **not** the Coster et al. embedding and is not labelled as one. Coster
et al. restate Lagarias-Odlyzko with a scaling constant `N` in their Section 2,
and their Section 3 modification - the one carrying the `0.9408...` bound -
centres the coordinates at one half. Neither is implemented here.

Candidate extraction is the paper's own step (3): a reduced row is a candidate
only if each of its first `n` coordinates is either `0` or one fixed non-zero `lambda`,
and a candidate is accepted only when `sum(bits_i * a_i) == M` holds exactly in
integer arithmetic. The search is bounded and disclosed - `n+1` rows per pass,
two passes (step (4) repeats on `sum(a_i) - M`), so at most `2(n+1)` candidates
are ever tested. **There is no brute-force fallback.** The exhaustive enumerator
in the module exists only to answer whether an instance is *ambiguous*, is
labelled as verifier-side ground truth, and is never reported as a recovery.

### What the attacker is given

`attackPublicOnly()` receives exactly `{ publicWeights, target, delta }`. It
cannot reach the private sequence, the modulus, the multiplier, its inverse or
the plaintext, and ground-truth comparison happens in the caller after it
returns. Two checks enforce that rather than asserting it: the attack is run
against an instance built from pinned public literals with no private key in
existence, and it is run through a `Proxy` that throws on any property read
outside those three.

### Arithmetic

Key generation, encryption, decryption and every candidate verification use
`BigInt`. Algorithm SV is run only for positive weights and its published
domain `1 <= M < sum(a_i)`. The exhibit rejects an all-zero message before key
generation. It can still encrypt and trapdoor-decrypt the all-one endpoint, but
the public lattice route refuses that endpoint by name rather than presenting it
as an Algorithm SV run.

The lattice goes to this lab's existing `number[][]` reducer. Before either
pass, the input screen requires `(n+1) * E^2 <= Number.MAX_SAFE_INTEGER`, where
`E = max(max a_i, M, sum(a_i)-M)`. Including the complement target is
load-bearing because Algorithm SV step (4) reduces a second basis. This screen
keeps both input bases exact, but it does **not** pretend every intermediate
Gram-Schmidt value is exact: `mu` uses division, and size reduction can grow
working-basis entries.

After each pass, a separate BigInt postcheck reconstructs the returned basis as
`U * inputBasis` and requires `det(U) = +/-1`. A failed postcheck is a refusal,
not a result. Thus floating-point decisions can change which exact basis is
returned or cause no candidate to be found, while no row is accepted unless it
is proved to belong to the original lattice and its decoded bits independently
satisfy the public subset sum in `BigInt`.

One consequence is a limit of the model rather than a fact about knapsacks: low
density needs large weights, and large weights spend that budget quadratically,
so low density and large `n` cannot be had together here.

### Primary sources

- R. C. Merkle and M. E. Hellman, "Hiding Information and Signatures in Trapdoor
  Knapsacks", *IEEE Transactions on Information Theory* **IT-24**(5), September
  1978, pp. 525-530. doi:[10.1109/TIT.1978.1055927](https://doi.org/10.1109/TIT.1978.1055927).
  Author copy: [www-ee.stanford.edu/~hellman/publications/30.pdf](https://www-ee.stanford.edu/~hellman/publications/30.pdf).
  Sections used: I p. 525, equations (1) and (2); II p. 526, equations (3)-(8)
  and the n=5 worked example, which this repository reproduces as a pinned
  known-answer check.
- A. Shamir, "A Polynomial-Time Algorithm for Breaking the Basic Merkle-Hellman
  Cryptosystem", *IEEE Transactions on Information Theory* **IT-30**(5),
  September 1984, pp. 699-704. doi:[10.1109/TIT.1984.1056964](https://doi.org/10.1109/TIT.1984.1056964).
  Presented at FOCS 1982 (doi:[10.1109/SFCS.1982.5](https://doi.org/10.1109/SFCS.1982.5)).
  Sections used: II (trapdoor pair), III (sawtooth curves, accumulation points,
  the window system, the abort rule, linear subintervals), IV (the abort
  analysis). Exhibit 7 implements it with the substitution stated above.
- H. W. Lenstra Jr., "Integer Programming with a Fixed Number of Variables",
  *Mathematics of Operations Research* **8**(4), 1983, pp. 538-548.
  doi:[10.1287/moor.8.4.538](https://doi.org/10.1287/moor.8.4.538). Cited as the
  Part 1 algorithm Exhibit 7 does **not** run.
- J. C. Lagarias and A. M. Odlyzko, "Solving Low-Density Subset Sum Problems",
  *Journal of the ACM* **32**(1), January 1985, pp. 229-246.
  doi:[10.1145/2455.2461](https://doi.org/10.1145/2455.2461). Sections used: 1
  p. 230 (density); 2 pp. 232-233 (Algorithm SV, basis (2.4), Propositions
  2.1-2.2); 3 pp. 233-234 (the sample space and Theorems 3.3, 3.5).
- J. C. Lagarias, "Performance Analysis of Shamir's Attack on the Basic
  Merkle-Hellman Knapsack Cryptosystem", ICALP 1984, pp. 312-323.
  [Author copy](https://dept.math.lsa.umich.edu/~lagarias/doc/1218attack.pdf),
  Section 2: the goal is a decryption pair `(W*, M*)` that need not be the
  encrypter's original `(W, M)`. Cited only to state the boundary between
  Shamir's attack and the Algorithm SV lesson accurately.
- A. K. Lenstra, H. W. Lenstra Jr. and L. Lovasz, "Factoring Polynomials with
  Rational Coefficients", *Mathematische Annalen* **261**, 1982, pp. 515-534.
  doi:[10.1007/BF01457454](https://doi.org/10.1007/BF01457454). Sections used:
  1 pp. 516-518, the reduced-basis definition (1.4)-(1.5) and Propositions
  (1.11) and (1.12). (1.12) is the licence for inspecting every reduced row
  rather than only the first.
- Y. Chen and P. Q. Nguyen, "BKZ 2.0: Better Lattice Security Estimates",
  *ASIACRYPT 2011*, pp. 1-20. doi:[10.1007/978-3-642-25385-0_1](https://doi.org/10.1007/978-3-642-25385-0_1).
  Used to describe projected blocks and the pruning, recursive preprocessing,
  radius optimization and early-abort machinery this toy omits. Its simulations
  concern high-dimensional random reduced bases and block sizes at least about 50;
  they do not calibrate this browser's beta=2-8 reducer.
- M. R. Albrecht, R. Player and S. Scott, "On the concrete hardness of Learning
  with Errors", IACR ePrint [2015/046](https://eprint.iacr.org/2015/046).
  Used for the attack-family taxonomy and small-secret distinction. The ePrint's
  2019 update explicitly warns that it is not a current cost reference. Any current
  estimator result must instead pin the maintained
  [lattice-estimator](https://github.com/malb/lattice-estimator/tree/67e4e7d7f658b572128c22698a0fb6226e1e8358)
  revision (reviewed here at commit `67e4e7d7f658b572128c22698a0fb6226e1e8358`).
- NIST, [FIPS 203](https://doi.org/10.6028/NIST.FIPS.203), August 2024.
  Used for current ML-KEM terminology, Module-LWE parameters and centered-binomial
  sampling. It does not publish the historical Kyber core-SVP table used below.
- CRYSTALS-Kyber, [Algorithm Specifications and Supporting Documentation,
  version 3.02](https://pq-crystals.org/kyber/data/kyber-specification-round3-20210804.pdf),
  August 4, 2021. Table 4 gives the historical Kyber512 primal core-SVP figures
  beta=406 and 118 classical bits. These are versioned historical estimates, not
  current FIPS 203 claims.
- M. J. Coster, A. Joux, B. A. LaMacchia, A. M. Odlyzko, C.-P. Schnorr and
  J. Stern, "Improved Low-Density Subset Sum Algorithms", *Computational
  Complexity* **2**, 1992, pp. 111-128.
  doi:[10.1007/BF01201999](https://doi.org/10.1007/BF01201999). Cited for the
  density definition, the oracle-conditional bounds, and the fact that its
  embeddings differ from the one implemented here.

The two load-bearing inequalities were read off **rendered images of the printed
pages**, not off extracted text: the OCR of both papers renders the `>=` in
Merkle-Hellman (2) as `>` and drops the prime on `a'` in (8). Both corruptions
change the mathematics. The paper's own n=5 example independently settles the
first - its step-2 residue is exactly `a'_2 = 196` and its printed answer is
`x_2 = 1`, which a strict `>` cannot produce.

## Exhibit 7 in detail: Shamir's attack on the key

**Merkle-Hellman is historical and broken. Do not use any of this for anything.**

Exhibit 6 attacks one ciphertext. Exhibit 7 attacks the key. It follows A. Shamir,
"A Polynomial-Time Algorithm for Breaking the Basic Merkle-Hellman
Cryptosystem", *IEEE Transactions on Information Theory* **IT-30**(5), 1984,
Sections II-IV (read from the Master Catalog copy, CL19014).

### What it does

In Shamir's notation a **trapdoor pair** is any pair of natural numbers `(W, M)`
such that `W * a_i mod M` is superincreasing and its sum is smaller than `M`.
With such a pair, `W * c mod M` is exactly the sum of the chosen transformed
weights, and the greedy pass reads every message off. The designer's pair
`(w^-1 mod m, m)` is one trapdoor pair; Shamir's algorithm finds one, "not
guaranteed to find the original modulus and multiplier" (Section III).

- **Part 1, accumulation points.** Put `V = W/M`. Each `V * a_i mod 1` is a
  sawtooth with minima at `q/a_i`. A trapdoor's `V` must lie just to the right
  of a minimum of every curve, so the minima of the first `l` curves must
  cluster: integers `p, q_2, ..., q_l` with `p*a_i - q_i*a_1` in a small window.
  Shamir aborts when there are `k` or more such `p` (his example: `k = 100`).
- **Part 2, linear pieces.** Inside `[p/a_1, (p+1)/a_1)` every curve is linear
  between its breaks, so "positive, superincreasing, sum below 1" is a set of
  linear inequalities in `V` whose solution is an open interval. The page takes
  the fraction with the smallest denominator inside it (continued-fraction
  descent), which is the smallest `M` and `W` Shamir asks for.

The window is rigorous, not tuned. For **any** trapdoor pair, the `n` positive
superincreasing terms sum to less than `M`, so term `i` is below `M / 2^(n-i)`.
That gives, for `i = 2..l`,

```
-a_i / 2^(n-1)  <  p*a_i - q_i*a_1  <  a_1 / 2^(n-i)
```

so every trapdoor pair lies in some scanned interval, Part 2 sees all of them,
and the pair returned has the **smallest modulus of any trapdoor pair** for that
key. The scan also keeps `p = 0`, which always passes and which the paper's
range starts after, so the search covers every `V`.

### The one substitution

Shamir finds the accumulation points with Lenstra's integer programming
algorithm in fixed dimension (and binary search on `p`). That is the step that
makes the attack polynomial. **This page does not run Lenstra's algorithm.** It
checks every `p` in `[0, a_1)` against the window conditions exactly, in exact
integer arithmetic, and refuses any `a_1 > 2^24`. That scan is exponential in the
bit length of `a_1` and says nothing about the cost of the real attack. The
decision is recorded in [docs/decisions-shamir.md](docs/decisions-shamir.md).

### The negative claim, and its fixture

*Keeping the designer's pair `(w^-1, m)` secret does not keep basic
Merkle-Hellman messages secret.* Load the 1978 paper's `n = 5` key and run: the
page finds `(W*, M*) = (611, 653)`, every check it prints is green (the
transformed weights `[9, 25, 70, 165, 349]` are superincreasing, their sum 618 is
below 653, all 32 messages decrypt, and the paper's ciphertext 15115 decrypts to
its printed bits), and the designer's `(3950, 8443)` was never found. The verdict
reads "DECRYPTS EVERY MESSAGE - AND IS NOT THE DESIGNER'S KEY". Sometimes the
smallest pair *is* the designer's: on Exhibit 6's seed-30 `n = 16`, `k = 1` key
(the one where Lagarias-Odlyzko fails) it is, and the page says so instead of
printing the usual verdict.

### Expected values

Shamir's paper prints no numerical example, so the expected values pinned in
`scripts/knapsack-verify.ts` and `tests/ui.spec.ts` come from
[`scripts/shamir-kat.py`](scripts/shamir-kat.py), a separate Python program
that shares no code or method with `src/shamir.ts`: it walks `M = 2, 3, ...`,
tries the multipliers that could make `W*a_1 mod M` small enough, and tests the
definition directly. It also counts accumulation points by walking `q` instead
of reducing residues. Its inputs are the 1978 paper's printed key and keys
already pinned for Exhibit 6.

| Key | `(W*, M*)` | designer `(w^-1, m)` | accumulation points, `l = 2..6` |
| --- | --- | --- | --- |
| Merkle-Hellman 1978, `n = 5` | (611, 653) | (3950, 8443) | 786, 201, 111, 111 |
| seed 1234, `n = 8`, `k = 14` | (3509, 18789) | (1242581, 6653421) | 34680, 1866, 226, 47, 15 |
| seed 1234, `n = 10`, `k = 9` | (9385, 33199) | (283993, 1004612) | 3000, 26, 5, 5, 4 |
| seed 1234, `n = 12`, `k = 6` | (29057, 73183) | (160929, 405316) | 483, 9, 7, 4, 4 |
| seed 30, `n = 16`, `k = 1` | (73147, 193452) | the same pair | 63494, 8, 8, 7, 4 |

### Shamir and Lagarias-Odlyzko side by side

| | Shamir (Exhibit 7) | Lagarias-Odlyzko (Exhibit 6) |
| --- | --- | --- |
| Attacks | the public key, once | one ciphertext at a time |
| Gives | a trapdoor pair that decrypts every message | the bits of that one message |
| Each further message | one multiplication mod `M*` and a greedy pass | a new lattice reduction |
| Density | not needed: polynomial for each fixed ratio of modulus size to `n` | guarantees for low density only |

The page fills a last row live, for the key on screen.

### What it does not do

- It attacks only the basic, single-iteration scheme with the weights in their
  published order. Shamir also handles a permuted order with extra work, and
  leaves multi-iteration Merkle-Hellman open; neither is run here.
- An abort (too many accumulation points for the chosen `l` and `k`) is Shamir's
  own rule and not a security result. His paper notes that changing `k` and `l`
  controls how often the algorithm gives up; the 1978 paper's five-weight key
  needs `k = 1000`, which the page sets when it loads that key, and says why.
- Nothing here bears on ML-KEM/Kyber or on any lattice standard.

## Challenge: Read the Knapsack Message Bits with LLL, in Python

The [Challenge panel](https://systemslibrarian.github.io/crypto-lab-lll-break/#challenge) lets
students write and run Python in the page. It has one exercise, at advanced level.

Every game makes a new toy Merkle-Hellman key with this lab's own `generateKeyPair(10, 6)` (10
public weights of at most 17 bits, density about 0.61) and encrypts a new random message of 10 bits,
not all 0 and not all 1, with `encryptBits`. Fresh randomness comes from the browser, not from the
seeded stream of Reproducible Labs.

| Call | What it gives |
| --- | --- |
| `oracle.info()` | `{"weights": [a_1, ..., a_10], "ciphertext": M}`. Free, at most 8 calls. Nothing private. |
| `oracle.reduce(basis)` | this lab's `lllReduce` with delta 0.99 (the constant of Exhibit 6), checked afterwards with `verifyExactLatticeTransform`. At most 2 calls. The basis must be square, 2 to 11 rows of whole numbers, linearly independent, and inside the same screen as Exhibit 6: rows x (largest number)^2 <= 2^53 - 1. |

The program returns `list[int]`: 10 bits, bit i for weight a_i. A game is won only when both of
these are true:

1. The bits encrypt to M (`verifyCandidate`).
2. They come out of a row that `oracle.reduce` returned for basis (2.4) of this game
   (`lagariasOdlyzkoBasis`, read with `readCandidateBits`): for M as they are, or for
   sum(a) - M with every bit flipped, as in Algorithm SV step (4).

The second rule is a change from a plain "the bits re-encrypt" rule, and it is deliberate. The key
generator allows at most 24 weights and the exact-arithmetic screen about 20, so trying all 2^n
messages, or meeting in the middle with 2^(n/2) sums, always fits in the 4-second limit of a game.
The game therefore also checks the lattice route: a program that never reduces basis (2.4) of its game
loses, even with the right bits, and the panel says "This game's basis was never reduced". The game
sees the oracle calls and the answer, not how the program chose its bits. So a program that reduces the right
basis, ignores the rows and then tries every message wins as well. The panel says this openly and
asks students to read the bits out of a row. The basis must be exactly (2.4), with the same signs and
the same order of rows: other bases can also work for this attack, but they do not count.

Predicted and measured results: the worked solution (two passes, as in Exhibit 6) won all 4,000
fresh games measured with this lab's LLL, 3,995 of them on the first pass. A separate program with its
own key generator and an all-integer LLL won 6,000 of 6,000, 5,995 of them on the first pass. The
starter and the control (the same program without `oracle.reduce`) win no game. An exception, a
wrong return type, a refused basis or a call over the limit stops the run as an error and is never
counted as a win.
Merkle-Hellman is historical and broken; the result says nothing about lattice-based standards.

The rules of the game are in `src/challenge/knapsack-bits.ts`. Python runs in the browser with
Pyodide, which is served from this site and is loaded only after the first run.

**Python kit.** The panel links to `lll-break-python-kit.zip`, which plays the same game on your
own computer with Python 3.10 or newer and nothing else. `python/labkit/lll.py` repeats this lab's
LLL step by step, so the kit returns the same reduced bases as the page. Its source is in
[`python/`](python/), with its own [README](python/README.md). The expected values in
`python/fixtures/knapsack-bits.json` were computed with exact rational arithmetic in a separate
script, not with this lab's code, and both the page tests and the kit tests reproduce them.

## Build & Verify

```bash
npm install
npm run verify          # algorithm, knapsack and Shamir (34 named checks) and guardrail verification
npm test                # kit: 19 Python tests; unit: 4 node tests, then 14 Vitest tests of the Challenge
npm run build           # reading-list check, publish-request test, type check, production build
npm run test:ui         # Playwright smoke and claims tests (41) against the built app
npm run test:a11y       # WCAG gate (2 drives) and the Challenge browser spec (14 tests), built app
npm run test:mutations  # 33 deliberate mistakes in Exhibits 6 and 7, each caught by a named check
npm run test:challenge-mutations   # 55 deliberate mistakes in the Challenge rules, each caught by a named test
```

## Documentation

Classroom-ready materials live in [`docs/`](docs/):

- [Glossary](docs/glossary.md) — every term, tied to where it appears in the app.
- [Model limitations](docs/model-limitations.md) — exactly what is modeled vs. simplified; read before teaching.
- [Worksheet](docs/worksheet.md) and [answer key](docs/answer-key.md).
- Timed labs: [30-min](docs/lab-30-min.md), [60-min](docs/lab-60-min.md), [90-min](docs/lab-90-min.md).

## Further reading

<!-- BEGIN GENERATED FURTHER READING -->

The research papers and specifications behind this lab: where each construction comes from, the attacks and analyses that test it, and the standards it follows. Each note says what that source adds to this lab.

- **Original LLL reduction paper.** Arjen K. Lenstra, Hendrik W. Lenstra Jr. and László Lovász. Factoring polynomials with rational coefficients. Mathematische Annalen 261, 515-534, 1982. [doi:10.1007/BF01457454](https://doi.org/10.1007/BF01457454). Defines the reduced basis, with the Lovász condition, and the reduction algorithm that Exhibits 2 and 3 step through and that every attack in this lab runs.
- **BKZ 2.0 and lattice security estimates.** Yuanmi Chen and Phong Q. Nguyen. BKZ 2.0: Better lattice security estimates. Advances in Cryptology (ASIACRYPT), LNCS 7073, 1-20, 2011. [doi:10.1007/978-3-642-25385-0_1](https://doi.org/10.1007/978-3-642-25385-0_1). Describes BKZ with the pruning, recursive preprocessing and early-abort improvements that the toy BKZ of Exhibit 4 leaves out, and simulates it at block sizes of about 50 and above, far beyond this browser's beta of 2 to 8.
- **Survey of attacks on LWE.** Martin R. Albrecht, Rachel Player and Sam Scott. On the concrete hardness of Learning with Errors. Journal of Mathematical Cryptology 9(3), 169-203, 2015. [doi:10.1515/jmc-2015-0016](https://doi.org/10.1515/jmc-2015-0016). Collects the algorithms that solve LWE, including the lattice-reduction route of Exhibits 4 and 5, with resource estimates for generic and small-secret instances; the 2019 note on its ePrint version warns that these figures are not a current cost reference.
- **ML-KEM comparison standard.** National Institute of Standards and Technology (US). Module-lattice-based key-encapsulation mechanism standard. FIPS 203, National Institute of Standards and Technology (U.S.), 2024. [doi:10.6028/NIST.FIPS.203](https://doi.org/10.6028/NIST.FIPS.203). The standardized construction used as background for the separate ML-KEM comparison.
- **Original trapdoor knapsack paper.** Ralph C. Merkle and Martin E. Hellman. Hiding information and signatures in trapdoor knapsacks. IEEE Transactions on Information Theory 24(5), 525-530, 1978. [doi:10.1109/TIT.1978.1055927](https://doi.org/10.1109/TIT.1978.1055927). Builds the public key by disguising a superincreasing sequence with modular multiplication, the key generation, encryption and trapdoor decryption that Exhibit 6 reproduces, and warns that such trapdoor knapsacks need not be as hard as the hardest knapsacks.
- **Polynomial-time break of basic Merkle-Hellman.** Adi Shamir. A polynomial-time algorithm for breaking the basic Merkle-Hellman cryptosystem. IEEE Transactions on Information Theory 30(5), 699-704, 1984. [doi:10.1109/TIT.1984.1056964](https://doi.org/10.1109/TIT.1984.1056964). Breaks the basic scheme of Exhibit 6, whose public weights are modular multiples of a superincreasing sequence, in polynomial time by computing a trapdoor pair from the public key alone: accumulation points of sawtooth minima, then linear pieces and the smallest fitting fraction W/M. Exhibit 7 runs it on toy keys, names its one substitution, and shows that the pair it finds decrypts every message without being the designer's.
- **Integer programming in fixed dimension.** H. W. Lenstra Jr. Integer programming with a fixed number of variables. Mathematics of Operations Research 8(4), 538-548, 1983. [doi:10.1287/moor.8.4.538](https://doi.org/10.1287/moor.8.4.538). The polynomial-time integer programming algorithm Shamir uses to find the accumulation points. Exhibit 7 does not run it: it checks every candidate instead, which only toy keys allow, and the page says so beside the controls.
- **Low-density subset-sum attack.** J. C. Lagarias and A. M. Odlyzko. Solving low-density subset sum problems. Journal of the ACM 32(1), 229-246, 1985. [doi:10.1145/2455.2461](https://doi.org/10.1145/2455.2461). Turns a subset-sum instance into a lattice whose short vector holds the message bits and looks for it with LLL; its basis (2.4) is the one Exhibit 6 reduces and the Challenge asks you to build.
- **Improved low-density attack.** Matthijs J. Coster, Antoine Joux, Brian A. LaMacchia, Andrew M. Odlyzko, Claus P. Schnorr and Jacques Stern. Improved low-density subset sum algorithms. Computational Complexity 2(2), 111-128, 1992. [doi:10.1007/BF01201999](https://doi.org/10.1007/BF01201999). Modifies the Lagarias-Odlyzko lattice and raises the density below which the message vector is almost always the shortest from 0.645 to 0.9408, a bound that assumes an oracle for shortest vectors; Exhibit 6 quotes both figures as history and runs the original basis, not this one.

<!-- END GENERATED FURTHER READING -->

## Related demos

<!-- BEGIN GENERATED RELATED DEMOS -->

- [Nonce Lattice](https://systemslibrarian.github.io/crypto-lab-nonce-lattice/)
- [LWE Hints](https://systemslibrarian.github.io/crypto-lab-lwe-hints/)
- [Kyber Vault](https://systemslibrarian.github.io/crypto-lab-kyber-vault/)
- [Frodo Vault](https://systemslibrarian.github.io/crypto-lab-frodo-vault/)

<!-- END GENERATED RELATED DEMOS -->

The page and these two lists share `src/reading.json` and `src/related.json`. Run `npm run reading:write` in the application directory after editing either; the build runs `npm run reading:check`. [The verification record](docs/doi-verification.json) records bibliographic metadata and editions. Existing cryptographic code and dated research claims are unchanged.

---

*Part of the [Crypto Lab](https://crypto-lab.systemslibrarian.dev/) suite.*

*"So whether you eat or drink or whatever you do, do it all for the glory of God." — 1 Corinthians 10:31*
