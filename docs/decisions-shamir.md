# Decisions: Exhibit 7, Shamir's attack on basic Merkle-Hellman

Roadmap row: "LLL Break | Shamir's 1982 attack on Merkle–Hellman | replaces Knapsack
Graveyard (50 papers)." This is an extension of the live lab, not a rebuild: one new
exhibit, one new module (`src/shamir.ts`), new checks, tests and mutations in the lab's
existing runners. Exhibit 6, the Challenge and their published expectations are unchanged
apart from two sentences that said Shamir's attack "is not implemented here", which the new
exhibit made false.

## Source

A. Shamir, "A Polynomial-Time Algorithm for Breaking the Basic Merkle-Hellman Cryptosystem",
IEEE Trans. Inf. Theory IT-30(5), 699-704, 1984, doi:10.1109/TIT.1984.1056964 (OpenAlex
checked 2027-01-01). The conference version is FOCS 1982, pp. 145-152,
doi:10.1109/SFCS.1982.5. Read in full from the Master Catalog copy CL19014 (the IEEE Xplore
PDF of the journal version). Sections II-IV are the ones implemented.

Notation: the roadmap brief wrote the search as "intervals of U/M" and the result as
"(U', M')". Shamir's paper uses `U_0` for the designer's multiplier and searches the ratio
`W/M`, where `W_0 = U_0^-1 mod M_0`; the recovered pair is a trapdoor pair `(W, M)`. The page
and the code use Shamir's letters, and Exhibit 6's existing README already wrote `(W*, M*)`.

## The algorithm as implemented

1. **Part 1.** For every `p` in `[0, a_1)`, test whether each curve `i = 2..l` has an integer
   `q_i` with `-a_i/2^(n-1) < p*a_i - q_i*a_1 < a_1/2^(n-i)`. Count how many `p` pass for each
   `l` at once. Abort when the count for the chosen `l` is at least `k` (Section III: "aborted
   if it finds more than a certain number k"; Section IV: "at least k"; the page uses the
   Section IV form). Each reported point is re-checked in BigInt.
2. **Part 2.** For each accumulation point, list every break `t/a_i` inside
   `[p/a_1, (p+1)/a_1)`, and on each open piece between breaks solve, exactly:
   `V*a_1 - r_1 > 0`; `(V*a_i - r_i) > sum_{j<i}(V*a_j - r_j)` for `i = 2..n`;
   `sum(V*a_i - r_i) < 1`. This is Shamir's system on p. 702. The fraction of least denominator
   strictly inside each non-empty piece is found by continued-fraction descent; the overall
   answer is the least `M`, then the least `W`.
3. **Postcheck.** The returned pair is checked against the definition directly before anything
   is reported. A failure would be a refusal; it is reachable only through a broken search
   (two mutations below reach it).

### Why the window is exact rather than tuned

Shamir's window is stated with bounds that depend on the key-size family (`2^(dn-n+i-1)`).
This lab uses a bound that holds for **every** trapdoor pair instead: the `n` positive,
strictly superincreasing terms sum to less than `M`, each partial sum more than doubles, so
term `i` is below `M/2^(n-i)`. With `V = W/M`, `p = floor(V*a_1)` and `q_i = floor(V*a_i)`,
`0 < V - q_i/a_i < 2^-(n-i)/a_i` for every `i`, and subtracting the `i = 1` case gives the
window above. Consequences, both checked:

- the designer's own `p` passes every window (named check);
- every trapdoor pair lies in the interval of some scanned `p`, so the pair returned is the
  trapdoor pair with the **smallest modulus** for the key. `scripts/shamir-kat.py` confirms this
  by brute force on the five pinned keys, and the e2e test re-confirms it for the 1978 key by
  trying every `(W, M)` with `M < 653`.

### p = 0

Shamir's `p` runs from 1 because his `p` indexes non-trivial minima (his Lemma 1 excludes
`j_i = 0`). The scan keeps `p = 0`, which always passes with every `j = 0`, so the search covers
every `V` and the smallest-modulus claim holds without a side condition. It costs one interval.
The transcript says so.

## The substitution (Part 1 only)

Shamir finds the accumulation points with Lenstra's integer programming algorithm in fixed
dimension plus binary search on the bits of `p`. **The page does not run Lenstra's
algorithm.** It scans every `p`, exactly, under an exactness screen, and refuses `a_1 > 2^24`
by name. The scan is exponential in the bit length of `a_1`; the real attack is polynomial
because of the step replaced. This is stated on the page (beside the controls, always visible,
`#sh-substitution`), in the transcript heading, in the README, in `docs/model-limitations.md`
and in the module header.

Alternatives considered and not taken:

- **Lenstra's algorithm itself.** Out of scope for a browser lab; it would also be the only
  part of the page a reader could not follow.
- **LLL-based simultaneous Diophantine approximation** (the route Lagarias and later
  Brickell-Odlyzko describe). It fits this lab's engine, but it finds a short vector, not the
  complete set of accumulation points, so the smallest-modulus claim and the count table would
  both have to go. At toy size the exhaustive scan is complete and exact, which is worth more
  here than a second, partial route. Neither the Brickell-Odlyzko survey nor Lagarias's
  performance analysis is cited for an algorithm, because neither algorithm is run.

## l and k

Shamir's example is `k = 100`, and `l = 4` for `n = 100`. At toy `n` the window of curve `i`
covers about `2^-(n-i)` of the residues, which is wide, so toy keys need more curves. The page
offers `l = 2..6` (default 5) and `k = 100` or `1000` (default 100). With these defaults the
seed-1234 `n = 8`, `k = 14` key of Exhibit 6 succeeds at `l = 5` (47 points) and aborts at
`l = 4` (226 points). The 1978 `n = 5` key keeps 111 points at `l = 4` and `l = 5`, so loading it
sets `l = 4`, `k = 1000`, and the status line says why, citing Shamir's remark that changing `k`
and `l` controls the failure fraction.

## Known-answer values

Shamir's paper prints no numerical example. Every expected value is computed by
`scripts/shamir-kat.py`, which shares no code and no method with `src/shamir.ts`: it walks
`M = 2, 3, ...`, enumerates the `W` with `W*a_1 mod M < M/2^(n-1)` through a modular inverse,
and tests the definition; it counts accumulation points by walking `q` near `p*a_i/a_1`, with no
residue trick. Inputs: the 1978 paper's printed key (Merkle-Hellman p. 526) and four keys
already pinned for Exhibit 6. Run `python3 -I scripts/shamir-kat.py` (about 6 seconds).

| Key | (W*, M*) | all W at M* | transformed weights | counts, l = 2..6 |
| --- | --- | --- | --- | --- |
| 1978 n=5 | (611, 653) | 611 | 9, 25, 70, 165, 349 | 786, 201, 111, 111 |
| seed 1234, n=8, k=14 | (3509, 18789) | 3509 | 17, 19, 138, 240, 611, 1394, 2847, 5882 | 34680, 1866, 226, 47, 15 |
| seed 1234, n=10, k=9 | (9385, 33199) | 9385 | 11, 26, 58, 130, 264, 533, 1078, 2155, 4327, 8669 | 3000, 26, 5, 5, 4 |
| seed 1234, n=12, k=6 | (29057, 73183) | 29057 | 5, 26, 39, ..., 23661 | 483, 9, 7, 4, 4 |
| seed 30, n=16, k=1 | (73147, 193452) | 73147 | the designer's own a' | 63494, 8, 8, 7, 4 |

## Negative claim (§4.1d)

Claim, scoped to the construction on the page: *keeping the designer's pair `(w^-1, m)` secret
does not keep basic Merkle-Hellman messages secret.* Fixture: the 1978 key, reached with the
"Load the 1978 paper's n=5 key" button. In that state all four rendered checks are green
(`[data-enforced="false"]` count 0), the headline reads "DECRYPTS EVERY MESSAGE - AND IS NOT THE
DESIGNER'S KEY", and the limitation text is visible without opening anything. The test that
asserts all three is "Shamir's trapdoor for the 1978 paper key decrypts everything and is not the
designer's key"; two mutations bite it (the claim text hidden; one check broken).

The claim is not that the recovered pair always differs. On the seed-30 `n = 16`, `k = 1` key
the smallest pair is the designer's, and the page prints a different headline there, covered by
its own test and its own mutation.

## Density contrast

"Works regardless of density" in the roadmap brief is stated on the page more carefully:
Shamir's complexity is polynomial in `n` for each fixed ratio `d` of modulus size to `n`, and
grows rapidly with `d`; it does not need low density. His Theorem 1 is proved for `d < 2`, with
Lagarias announcing a bound for the whole range (Section IV). The page's comparison row says
"not needed", and the live row shows Shamir succeeding on the seed-30 key where
Lagarias-Odlyzko finds no candidate.

## Tests and mutations added

- 10 named checks in `scripts/knapsack-verify.ts` (24 -> 34).
- 9 Playwright tests in `tests/ui.spec.ts` (32 -> 41), including two independent
  re-derivations from the raw JSON and the §4.1d fixture.
- 3 new a11y gate states in `e2e/gate.ts` (recovered with the negative claim, abort, refusal);
  the disclosure count there moves from 13 to 15.
- 14 mutations in `scripts/knapsack-mutations.mjs` (19 -> 33): 9 on `src/shamir.ts` owned by
  pure checks, 5 on `src/main.ts` owned by browser tests.

## Infrastructure notes

- Both Playwright configs now read `LAB_PORT` (default unchanged: 4606 and 4372; CI never sets
  it). This session ran everything on 4786 because the machine is shared.
- The container's Playwright browser cache lacked the build this lab's `@playwright/test`
  1.66.1 needs (chromium 1260); it was installed with `npx playwright install chromium` before
  the baseline. No repository change.
- `mutation-evidence-challenge.json` is rewritten by every full `test:challenge-mutations` run.
  Its artifact hashes already differed from the committed file at baseline, before any change
  (toolchain drift); the committed file is the final run's.

## Baseline before any change (2027-01-01)

Python kit 19/19 (python3) and 19/19 (3.14); unit 4 node + 14 Vitest; `verify` (algo, 24
knapsack checks, guardrails) green; `reading:check` green (8 entries); build green; Playwright UI
32/32; a11y 16/16; `test:mutations` 19/19; `test:challenge-mutations` 55/55. Nothing was red.
