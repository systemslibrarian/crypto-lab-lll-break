import './style.css';
import { bkzReduce, buildLWELattice, generateLWE, recoverFromReducedBasis } from './bkz';
import { determinant, lllReduce, orthogonalityDefect, shortestVectorInBasis } from './lll';
import { dot, gramSchmidt, norm, type Basis, type Vec } from './lattice';
import {
  arithmeticBudget,
  attackPublicOnly,
  decryptWithTrapdoor,
  density,
  encryptBits,
  enumerateSolutions,
  firstNonSuperincreasingIndex,
  generateKeyPair,
  lagariasOdlyzkoBasis,
  plaintextVectorInLattice,
  sumOf,
  verifyCandidate,
  type ArithmeticBudget,
  type MerkleHellmanKeyPair,
  type PublicKnapsackInstance,
} from './knapsack';
import {
  decryptEveryMessage,
  decryptWithTrapdoorPair,
  shamirAttack,
  type PublicKeyOnly,
  type ShamirResult,
} from './shamir';
import { getSeed, randomIntInclusive, setSeed } from './rng';
import { mountLllBreakChallenge } from './student-challenge';

const app = document.querySelector<HTMLDivElement>('#app');
if (!app) {
  throw new Error('Missing app root');
}

app.innerHTML = `
<a class="skip-link" href="#main-content">Skip to main content</a>

<main id="main-content">
<header class="cl-hero">
  <div class="cl-hero-main">
    <h1 class="cl-hero-title">LLL / BKZ</h1>
    <p class="cl-hero-sub">Lattice reduction · LWE reduce-and-recover</p>
    <p class="cl-hero-desc">Step through LLL and BKZ basis reduction, then watch them break a toy Learning With Errors instance by surfacing the short (-s, e, ±1) vector from a primal embedding.</p>
  </div>
  <aside class="cl-hero-why" aria-label="Why it matters">
    <span class="cl-hero-why-label">WHY IT MATTERS</span>
    <p class="cl-hero-why-text">Quantum computers exist today. Fault tolerance controls errors. Q-Day also requires the scale and speed to break real public-key systems. ML-KEM (derived from Kyber) and ML-DSA (derived from Dilithium) use module-lattice problems and aim to stay secure even then. The small ordinary lattices here illustrate the geometry. Their results do not measure the security of either standard.</p>
  </aside>
</header>
<aside class="challenge-callout" aria-label="Student challenge"><a href="#challenge">🎯 Challenge — write your own attack in Python and measure it →</a></aside>
<nav class="exhibit-strip" aria-label="Exhibits">
  <ol role="list">
    <li><a class="exhibit-strip-item" href="#exhibit-1"><span class="exhibit-strip-num" aria-hidden="true">01</span> What Is a Lattice?</a></li>
    <li><a class="exhibit-strip-item" href="#exhibit-2"><span class="exhibit-strip-num" aria-hidden="true">02</span> Gram-Schmidt</a></li>
    <li><a class="exhibit-strip-item" href="#exhibit-3"><span class="exhibit-strip-num" aria-hidden="true">03</span> LLL Step-by-Step</a></li>
    <li><a class="exhibit-strip-item" href="#exhibit-4"><span class="exhibit-strip-num" aria-hidden="true">04</span> Break a Toy LWE Instance</a></li>
    <li><a class="exhibit-strip-item" href="#exhibit-5"><span class="exhibit-strip-num" aria-hidden="true">05</span> Parameter Explorer</a></li>
    <li><a class="exhibit-strip-item" href="#exhibit-6"><span class="exhibit-strip-num" aria-hidden="true">06</span> Knapsack Trapdoors and the Limits of Worst-Case Hardness</a></li>
    <li><a class="exhibit-strip-item" href="#exhibit-7"><span class="exhibit-strip-num" aria-hidden="true">07</span> Shamir's Attack on the Key</a></li>
    <li><a class="exhibit-strip-item" href="#challenge"><span class="exhibit-strip-num" aria-hidden="true">08</span> Challenge</a></li>
  </ol>
</nav>
<section class="exhibit" id="lab-controls" aria-labelledby="lab-controls-title">
  <h2 id="lab-controls-title">Reproducible Labs</h2>
  <p class="objective"><strong>Goal:</strong> make any run repeatable. Enter a numeric seed to make all randomness deterministic - the same seed and parameters always produce the same instance - or leave it blank for fresh crypto-random exploration. "Copy lab link" puts the whole setup in the URL so every student opens the identical lab.</p>
  <div class="controls-row">
    <label>Seed (blank = random)
      <input id="lab-seed" type="text" inputmode="numeric" autocomplete="off" placeholder="e.g. 1234" />
    </label>
    <label>Canonical lab
      <select id="lab-preset">
        <option value="">-- choose a lab --</option>
        <option value="swap-cascade">LLL swap cascade</option>
        <option value="delta-sensitivity">Delta sensitivity</option>
        <option value="toy-lwe-success">Toy LWE success</option>
        <option value="bkz-helps">BKZ helps</option>
        <option value="kyber-failure">Kyber-like failure</option>
      </select>
    </label>
    <button id="lab-apply-seed" type="button" class="btn">Apply seed</button>
    <button id="lab-copy-link" type="button" class="btn">Copy lab link</button>
  </div>
  <p class="mono" id="lab-status" role="status" aria-live="polite">Mode: crypto-random (not reproducible).</p>
</section>
<section class="exhibit" id="exhibit-1" aria-labelledby="exhibit-1-title">
  <h2 id="exhibit-1-title">Exhibit 1 - What Is a Lattice?</h2>
  <p class="objective"><strong>Goal:</strong> see that many different bases generate the same lattice, and that the absolute determinant (fundamental-cell area) is invariant under unimodular basis changes.</p>
  <div class="primer">
    <p class="primer-lead"><strong>New here? Start with this.</strong> A <em>lattice</em> is an evenly spaced grid of points that stretches out forever in every direction - think of every corner where the lines cross on a sheet of graph paper, but the grid can be tilted and stretched. Two arrows, the <em>basis</em>, describe the whole grid: stand at the origin, take any whole number of steps along the first arrow and any whole number along the second, and wherever you land is a lattice point.</p>
    <p class="primer-lead">Here is the key idea the rest of this tour is built on: <strong>the same grid of points can be described by many different pairs of arrows</strong>. A short, tidy, near-perpendicular pair and a long, skewed, awkward pair can trace out the exact same dots. Reduction (Exhibits 3-4) is the art of trading an ugly basis for a tidy one <em>without moving a single point</em>. The <strong>absolute determinant</strong> gives the area of one grid cell. Drag a slider to change the basis freely. Then click “Same lattice, different basis” to apply a reversible integer basis change. That operation preserves every lattice point and the cell area.</p>
  </div>
  <div class="grid two">
    <div>
      <canvas id="lattice-canvas" width="500" height="400" role="img" aria-label="2D lattice canvas"></canvas>
      <p class="canvas-legend">
        <span class="lg lg-red">red</span> your input basis ·
        <span class="lg lg-green">green</span> current basis ·
        <span class="lg lg-dot">dots</span> lattice points
      </p>
      <p class="mono det-line">
        <span id="det-label"></span>
        <button type="button" id="det-help" class="info-dot" aria-label="What does the determinant mean?" title="Absolute determinant gives the area of one grid cell."></button>
      </p>
      <p class="det-tip" id="det-tip" hidden>A row swap can change the sign of the determinant. Its magnitude gives the cell area. Different lattices can have the same cell area.</p>
      <p class="mono" id="same-lattice-label" role="status" aria-live="polite"></p>
    </div>
    <div>
      <label>b1 angle <input id="b1-angle" type="range" min="0" max="180" value="25" /></label>
      <label>b1 length <input id="b1-len" type="range" min="1" max="10" value="5" /></label>
      <label>b2 angle <input id="b2-angle" type="range" min="0" max="180" value="95" /></label>
      <label>b2 length <input id="b2-len" type="range" min="1" max="10" value="4" /></label>
      <button id="same-lattice-btn" type="button" class="btn" aria-describedby="same-lattice-label">Same lattice, different basis</button>
      <p>
        A lattice is all integer combinations of two basis vectors. The absolute determinant equals the area of the
        fundamental parallelogram, an invariant under unimodular basis changes.
      </p>
    </div>
  </div>
  <details class="selfcheck">
    <summary>Can you answer this now?</summary>
    <p>Q: You click "Same lattice, different basis" and the determinant label does not change. Why must that be the case? A: The new basis is the old one multiplied by an integer matrix with determinant +-1 (unimodular). Multiplying basis vectors by such a matrix re-labels the same set of lattice points, so the fundamental-cell area - the absolute determinant - is preserved even though the vectors look different.</p>
  </details>
</section>

<section class="exhibit" id="exhibit-2" aria-labelledby="exhibit-2-title">
  <h2 id="exhibit-2-title">Exhibit 2 - Gram-Schmidt Orthogonalization</h2>
  <p class="objective"><strong>Goal:</strong> compute the Gram-Schmidt vectors b*, read the mu coefficients, and use them to decide the Lovasz condition.</p>
  <div class="grid two">
    <div>
      <div class="matrix-grid">
        <label class="sr-only" for="gso-a11">GSO matrix row 1 column 1</label>
        <input id="gso-a11" type="number" inputmode="numeric" value="3" />
        <label class="sr-only" for="gso-a12">GSO matrix row 1 column 2</label>
        <input id="gso-a12" type="number" inputmode="numeric" value="1" />
        <label class="sr-only" for="gso-a21">GSO matrix row 2 column 1</label>
        <input id="gso-a21" type="number" inputmode="numeric" value="1" />
        <label class="sr-only" for="gso-a22">GSO matrix row 2 column 2</label>
        <input id="gso-a22" type="number" inputmode="numeric" value="2" />
      </div>
      <button id="gso-next" type="button" class="btn">Next</button>
      <pre id="gso-text" class="mono panel" tabindex="0" role="region" aria-label="Gram-Schmidt output"></pre>
      <p class="panel">
        Gram-Schmidt vectors and mu coefficients are floating point. Basis vectors remain exact integers.
      </p>
    </div>
    <div>
      <canvas id="gso-canvas" width="500" height="360" role="img" aria-label="Gram-Schmidt visualization"></canvas>
      <p class="canvas-legend">
        <span class="lg lg-red">red</span> input basis b1, b2 ·
        <span class="lg lg-green">green</span> current basis ·
        <span class="lg lg-cyan">dashed cyan</span> Gram-Schmidt directions b1*, b2* ·
        <span class="lg lg-dot">dots</span> lattice points
      </p>
    </div>
  </div>
  <details class="selfcheck">
    <summary>Can you answer this now?</summary>
    <p>Q: mu21 measures what, and why does LLL round it to the nearest integer during size reduction? A: mu21 = &lt;b2, b1*&gt; / &lt;b1*, b1*&gt; is how much of b1* sits inside b2. Subtracting round(mu21)*b1 from b2 removes that overlap using an integer multiple, which keeps b2 a lattice vector while shrinking it - you cannot subtract the exact real multiple without leaving the lattice.</p>
  </details>
</section>

<section class="exhibit" id="exhibit-3" aria-labelledby="exhibit-3-title">
  <h2 id="exhibit-3-title">Exhibit 3 - LLL Step-by-Step</h2>
  <p class="objective"><strong>Goal:</strong> predict whether LLL will size-reduce, swap, or advance at each step - and watch the metrics confirm the lattice never changes (det fixed, transform U unimodular).</p>
  <div class="controls-row">
    <label>Dimension
      <select id="lll-dim">
        <option value="2">2D</option>
        <option value="3">3D</option>
      </select>
    </label>
    <label>Delta <input id="lll-delta" type="range" min="0.5" max="0.999" step="0.001" value="0.75" /></label>
    <button type="button" class="btn preset" data-preset="random2d">Random bad 2D</button>
    <button type="button" class="btn preset" data-preset="classic">Classic example</button>
    <button type="button" class="btn preset" data-preset="near">Near-orthogonal</button>
    <button type="button" class="btn preset" data-preset="challenge3d">3D challenge</button>
    <button type="button" class="btn preset" data-preset="qary">LWE-style q-ary</button>
  </div>
  <label class="sr-only" for="lll-matrix">LLL input basis matrix, one row of space-separated integers per line</label>
  <textarea id="lll-matrix" class="mono" rows="4" aria-label="LLL input basis matrix, one row of space-separated integers per line">19 2
7 1</textarea>
  <div class="controls-row">
    <button id="lll-step" type="button" class="btn">Step</button>
    <button id="lll-auto" type="button" class="btn">Auto</button>
    <button id="lll-reset" type="button" class="btn">Reset</button>
  </div>
  <div class="grid two">
    <div>
      <canvas id="lll-canvas" width="420" height="420" role="img" aria-label="LLL basis evolution canvas"></canvas>
      <p class="canvas-legend">
        <span class="lg lg-red">red</span> input basis (fixed) ·
        <span class="lg lg-green">green</span> current reduced basis ·
        <span class="lg lg-cyan">dashed cyan</span> Gram-Schmidt directions ·
        <span class="lg lg-dot">dots</span> lattice points
      </p>
      <canvas id="defect-chart" width="420" height="140" role="img" aria-label="Orthogonality defect chart"></canvas>
    </div>
    <div>
      <div id="lll-log" class="panel mono log" aria-live="polite" tabindex="0" role="region" aria-label="LLL step log"></div>
      <pre id="lll-metrics" class="panel mono" tabindex="0" role="region" aria-label="LLL metrics"></pre>
    </div>
  </div>
  <details class="selfcheck">
    <summary>Can you answer this now?</summary>
    <p>Q: After many size-reductions and swaps the basis vectors are completely different numbers, yet "Lattice det |det B|" never changes. What else shows that the points stayed the same? A: The displayed integer matrix U takes the original basis to the reduced basis and has determinant +1 or −1. Its inverse also has integer entries, so each basis generates exactly the same points. Equal cell areas alone leave that question open.</p>
  </details>
  <p class="source-note">Source boundary: the size-reduction and Lovasz tests follow Lenstra-Lenstra-Lovasz (1982), equations (1.4)-(1.5) and algorithm (1.15). LLL guarantees a short approximation; it does not promise an exact shortest vector.</p>
</section>

<section class="exhibit" id="exhibit-4" aria-labelledby="exhibit-4-title">
  <h2 id="exhibit-4-title">Exhibit 4 - Break a Toy LWE Instance</h2>
  <p class="objective"><strong>Goal:</strong> derive why (-s, e, &plusmn;1) is short in the primal embedding, then recover s only when reduction actually exposes that vector - never confusing it with the brute-force baseline.</p>
  <p>
    The instance b = A s + e (mod q) is placed in a primal (Kannan) embedding whose rows are
    [I | A&#7488; | 0], [0 | qI | 0], [0 | b | 1]. The vector (-s, e, &plusmn;1) is short and can be
    surfaced by LLL or this toy block reducer on selected tiny fixtures; when that happens, the secret
    is read straight off the first block. That recovery is genuine lattice reduction. The separately
    labelled exhaustive-search baseline appears only when reduction fails.
  </p>
  <details class="model-note">
    <summary>What this toy BKZ models / omits</summary>
    <p>
      Models: LLL preprocessing, exact enumeration of this demo's small unprojected block spans,
      lattice-preserving insert-and-reduce, tours, and convergence logging - the shape of BKZ
      reasoning. Omits: projected-block handling, pruning, recursive preprocessing, optimized
      enumeration radii, early abort, floating-point/precision engineering, progressive and modern
      BKZ variants, and real cost models. It also covers one primal-embedding attack family, not the
      dual, decoding, hybrid, or small-secret attack portfolio. Consequence: it teaches how BKZ
      thinks, not production cryptanalysis - use a lattice estimator and a real reduction library for
      security claims.
    </p>
  </details>
  <div class="callout-compare">
    <strong>delta vs beta - the two reduction knobs, side by side.</strong>
    <span class="mono">delta</span> (Exhibit 3) tunes how hard <em>LLL</em> tries: higher delta
    demands a better-ordered basis and triggers more swaps.
    <span class="mono">beta</span> (below) is the size of the unprojected block span this demo
    enumerates exactly - <span class="mono">beta=2</span> runs plain LLL, and larger beta runs the
    toy block reducer and can reach shorter first
    vectors on the same input. They are two points on one spectrum: reduction strength.
  </div>
  <div class="controls-row">
    <label>n <input id="lwe-n" type="range" min="2" max="12" value="4" /></label>
    <label>q <input id="lwe-q" type="range" min="7" max="257" value="71" /></label>
    <label>sigma <input id="lwe-sigma" type="range" min="1" max="10" value="2" /></label>
    <label>beta <input id="lwe-beta" type="range" min="2" max="8" value="2" /></label>
    <button id="lwe-generate" type="button" class="btn">Generate LWE Instance</button>
    <button id="lwe-attack" type="button" class="btn">Run LLL/BKZ Attack</button>
    <button id="kyber-try" type="button" class="btn warn">Try Kyber-512 parameters</button>
  </div>
  <progress id="lwe-progress" max="100" value="0" aria-label="LWE attack progress"></progress>
  <div class="lwe-meter panel" role="status" aria-live="polite">
    <div class="lwe-meter-head mono" id="lwe-meter-text">Norm-gap confidence: waiting for attack run.</div>
    <div class="lwe-meter-track" aria-hidden="true">
      <div id="lwe-meter-fill" class="lwe-meter-fill"></div>
    </div>
  </div>
  <p class="meter-caption">
    <strong>What am I looking at?</strong> This measures how close the shortest vector reduction
    actually found is to the expected-distribution length of the target
    <span class="mono">(-s, e, 1)</span> vector. <strong>100%</strong> means only that reduction
    found a vector at or below that expected reference. The exact-secret comparison decides whether
    the secret was exposed. A lower number means the shortest vector is still that many times too
    long. This is a continuous norm comparison, not a success verdict.
  </p>
  <div class="embed-viz" id="embed-viz">
    <h3 class="embed-title">The embedding, by block <span class="embed-hint">(generate an instance to populate)</span></h3>
    <p class="embed-caption">
      Each row is a lattice generator. The columns split into three blocks:
      <span class="blk-key blk-secret">secret block (n)</span>,
      <span class="blk-key blk-error">error / q-ary block (m)</span>, and the
      <span class="blk-key blk-embed">embed column (1)</span>. The bottom row is
      <span class="blk-key blk-target">the target [0 | b | 1]</span>. The attack's whole idea:
      take that bottom row and subtract s<sub>i</sub> times row i for every secret index i.
      Everything in the error block collapses (mod q) down to the tiny error e, and the short
      vector <strong>(-s, e, &plusmn;1)</strong> emerges - the secret, sitting right there in the
      first block.
    </p>
    <div class="embed-grid-wrap" tabindex="0" role="region" aria-label="LWE embedding block matrix">
      <table class="embed-grid" id="embed-grid" aria-live="polite">
        <caption class="sr-only">Primal embedding lattice, columns grouped as secret, error/q-ary, and embed blocks</caption>
      </table>
    </div>
    <div class="embed-controls">
      <button id="embed-collapse" type="button" class="btn" disabled aria-describedby="embed-collapse-note">Show the short vector emerge</button>
      <span id="embed-collapse-note" class="embed-collapse-note">Runs the bottom-row minus sum(s&middot;row) cancellation, one term at a time.</span>
    </div>
  </div>
  <pre id="lwe-output" class="panel mono" aria-live="polite" tabindex="0" role="region" aria-label="LWE attack output"></pre>
  <details class="selfcheck">
    <summary>Can you answer this now?</summary>
    <p>Q: The output says "Lattice attack result: FAILED" but "Teaching baseline: brute force found the secret". Did you break LWE? A: No. Brute force just enumerated every candidate secret - it is exhaustive search, not lattice reduction, and it only works because the toy secret space is tiny. A genuine lattice break requires reduction to expose the (-s, e, +-1) vector. Counting the baseline as a break is exactly the mistake this exhibit guards against.</p>
  </details>
</section>

<section class="exhibit" id="exhibit-5" aria-labelledby="exhibit-5-title">
  <h2 id="exhibit-5-title">Exhibit 5 - Parameter Explorer</h2>
  <p class="objective"><strong>Goal:</strong> explain why tiny parameters fall to LLL/BKZ while Kyber-like dimensions push the required block size - and the cost - out of reach.</p>
  <label>n <input id="explore-n" type="range" min="4" max="256" value="8" /></label>
  <div class="grid two">
    <pre id="explore-left" class="panel mono" tabindex="0" role="region" aria-label="Parameter explorer, left column"></pre>
    <pre id="explore-right" class="panel mono" tabindex="0" role="region" aria-label="Parameter explorer, right column"></pre>
  </div>
  <p class="heuristic-note">
    <strong>Rough teaching model, not a security estimate - and it does not extrapolate.</strong>
    The formula <span class="mono">beta &asymp; n / (2&middot;log2(q/sigma))</span> only carries the
    <em>shape</em> of the dependence: beta rises with dimension and falls as the noise-to-modulus
    gap widens. Its absolute values are wrong outside the toy regime, and badly so. Slide n to 256
    with Kyber's q and it returns <span class="mono">beta&asymp;11</span>, cost
    <span class="mono">~2^3</span>. For historical comparison, Kyber v3.02 Table 4 reports
    <span class="mono">beta=406</span> and 118-bit classical core-SVP hardness - about
    37x on beta, and the difference between "trivial" and "out of reach". These
    are historical Kyber v3.02 Table 4 figures, not a current FIPS 203 estimate. The
    <span class="mono">n&asymp;50</span> marker on the chart is not derived from this formula either;
    it is a hand-placed reminder of roughly where a browser-scale reduction stops finding the target,
    not a security boundary.
    Real numbers come from the
    <a href="https://github.com/malb/lattice-estimator" target="_blank" rel="noopener">lattice estimator</a>,
    which models sieving/BKZ cost far more carefully.
    <button type="button" id="beta-help" class="info-dot" aria-label="Why does this lab use the beta heuristic?" title="This lab-authored directional heuristic makes beta rise with dimension and fall as q/sigma grows. It is not derived by a cited estimator paper."></button>
  </p>
  <p class="det-tip" id="beta-tip" hidden>
    Why the lab chose this formula: it is a lab-authored directional heuristic that makes beta rise
    with dimension n and fall as q/sigma grows. No cited paper derives this expression, and it drops
    the attack choices, constants, success model, and corrections a maintained estimator keeps.
    <a href="https://pq-crystals.org/kyber/data/kyber-specification-round3-20210804.pdf" target="_blank" rel="noopener">Kyber v3.02 Table 4</a>
    instead reports the historical Kyber512 core-SVP figures beta=406 and 118 classical bits. Those
    are versioned historical figures, not a current FIPS 203 estimate; use the formula only for the
    direction of the toy curve.
  </p>
  <canvas id="threshold-chart" width="900" height="260" role="img" aria-label="Security threshold chart: rough teaching model of how required BKZ block size and cost climb with dimension n"></canvas>
  <p>
    ML-KEM (Kyber), FrodoKEM, ML-DSA (Dilithium), and FALCON all rely on LLL/BKZ failing at chosen parameters.
    Note also what <span class="mono">n</span> means for each: for ML-KEM-512 the LWE dimension is 512
    (<span class="mono">k=2</span> polynomials of degree 256), and the primal embedding lattice is
    roughly 1025-dimensional - so the slider's <span class="mono">n</span> is not the same quantity
    as the 256 that appears in Kyber's name.
  </p>
  <details class="selfcheck">
    <summary>Can you answer this now?</summary>
    <p>Q: Moving n upward, the required block size beta and the cost exponent climb steeply. Which single fact makes real lattice schemes secure? A: BKZ cost grows roughly as 2^(0.292*beta), and the beta needed to find the short vector grows with the dimension. At Kyber-like parameters the required beta puts the cost far beyond practical resources - the attack shape still exists, it is just computationally out of reach. (This is intuition, not a certified security estimate.)</p>
  </details>
</section>

<section class="exhibit" id="exhibit-6" aria-labelledby="exhibit-6-title">
  <h2 id="exhibit-6-title">Exhibit 6 - Knapsack Trapdoors and the Limits of Worst-Case Hardness</h2>
  <p class="objective"><strong>Goal:</strong> build a real (toy) Merkle-Hellman trapdoor knapsack, encrypt with it, decrypt with the trapdoor, and then read the message bits back out of <em>public data alone</em> by handing a Lagarias-Odlyzko lattice to the same LLL engine Exhibits 3 and 4 drive. Then say exactly why "subset sum is NP-complete" never protected it.</p>

  <p class="heuristic-note">
    <strong>Historical and broken. Do not use this for anything.</strong>
    Merkle-Hellman (1978) was an early public-key encryption proposal, and it did not survive the 1980s.
    What runs below recovers <strong>message bits</strong> from one ciphertext in selected toy low-density instances.
    It learns no original or equivalent decryption pair, and it is <strong>not</strong>
    <a href="https://dept.math.lsa.umich.edu/~lagarias/doc/1218attack.pdf" target="_blank" rel="noopener noreferrer">Shamir's attack</a>,
    which seeks a usable pair that need not equal the encrypter's original trapdoor; <a href="#exhibit-7">Exhibit 7</a> runs that one.
    Failure to recover here is <strong>not</strong> a security result, and nothing in this exhibit bears on ML-KEM/Kyber,
    on any production parameter set, or on worst-case lattice hardness.
  </p>

  <div class="controls-row">
    <label>Weights n
      <select id="mh-n">
        <option value="8" selected>8</option>
        <option value="10">10</option>
        <option value="12">12</option>
        <option value="16">16</option>
      </select>
    </label>
    <label>Private weight scale k (bits) <input id="mh-scale" type="range" min="1" max="20" value="14" /></label>
    <label>Message bits b1..bn
      <input id="mh-bits" type="text" inputmode="numeric" autocomplete="off" spellcheck="false" value="01101001" />
    </label>
  </div>
  <div class="controls-row">
    <button id="mh-generate" type="button" class="btn">Generate Knapsack Key</button>
    <button id="mh-decrypt" type="button" class="btn" disabled>Decrypt with Trapdoor</button>
    <button id="mh-attack" type="button" class="btn" disabled>Run LLL Attack (public data only)</button>
  </div>
  <p class="mono" id="mh-status" role="status" aria-live="polite">No key yet. Press Generate. Apply a seed in Reproducible Labs first if you want the same key every time.</p>
  <p class="mono" id="mh-hint">To watch the attack <em>fail</em>, reproducibly: seed <strong>30</strong>, n = <strong>16</strong>, k = <strong>1</strong>, message <strong>0110100101100101</strong>. The trapdoor still decrypts that instance perfectly - what failed is this browser-scale attack, not the scheme, and that is not a security result. In the fixed seeds 1-80 sweep, 7 fail at k = 1, 2 fail at k = 3, and none fail at k = 5. That trend is measured, not monotone seed by seed, and eighty toy instances at one dimension is a count, not a threshold.</p>

  <div class="grid two">
    <pre id="mh-keys" class="panel mono" tabindex="0" role="region" aria-label="Merkle-Hellman key material"></pre>
    <pre id="mh-basis" class="panel mono" tabindex="0" role="region" aria-label="Lagarias-Odlyzko lattice basis"></pre>
  </div>
  <pre id="mh-output" class="panel mono" aria-live="polite" tabindex="0" role="region" aria-label="Knapsack trapdoor and attack transcript"></pre>

  <p class="heuristic-note" id="mh-limits">
    <strong>What the density number is, and what it is not.</strong>
    Density is <span class="mono">d = n / log2(max a_i)</span> over the <em>public</em> weights - the convention of
    Lagarias-Odlyzko (1985, Section 1) and, identically, Coster et al. (1992, equation 1.2). The published bounds
    <span class="mono">0.645</span> (as stated by Lagarias-Odlyzko) and <span class="mono">0.9408...</span> (Coster et al.)
    are <strong>conditional on a shortest-vector oracle</strong>, which LLL is not; with real LLL the rigorous
    statement is only <span class="mono">d &lt; c/n</span>. Those theorems also describe a sample space of
    <em>independently uniform</em> weights, while Merkle-Hellman weights are generated jointly as
    <span class="mono">w&middot;a' mod m</span> from one superincreasing <span class="mono">a'</span> and shared <span class="mono">w,m</span>. So the bounds are
    quoted here as history, not borrowed as authority. <strong>This exhibit does not display a density threshold</strong>,
    because a handful of toy instances cannot locate one.
    Algorithm SV itself assumes positive weights and <span class="mono">1 &le; M &lt; sum(a_i)</span>. This exhibit rejects
    the all-zero input before key generation; it can still trapdoor-decrypt the all-one endpoint, but sends neither endpoint
    to LLL. Its input screen covers both targets
    <span class="mono">M</span> and <span class="mono">sum(a_i)-M</span>. After each floating-point LLL run, an independent
    BigInt check requires <span class="mono">reducedBasis = U&middot;inputBasis</span> and <span class="mono">det(U)=&plusmn;1</span>
    before any candidate is considered.
  </p>

  <details class="selfcheck">
    <summary>Can you answer this now?</summary>
    <p>Q: Subset sum is NP-complete. Why did that never make Merkle-Hellman secure? A: NP-completeness is a statement about the <em>hardest</em> instances of a problem, and a cryptosystem is a <em>distribution</em> of instances. Merkle-Hellman does not sample hard knapsacks - it samples <span class="mono">a_i = w&middot;a'_i mod m</span> for a superincreasing <span class="mono">a'</span>, which is a vanishingly small, highly structured subclass. Merkle and Hellman wrote this themselves on page 525: the knapsack problem "is only difficult from a worst case point of view", and their trapdoor knapsacks "form a proper subset of all possible knapsacks, and their solutions are therefore not necessarily as difficult as for the hardest knapsacks. It is the hardest knapsacks with which NP theory is concerned." The lattice attack never touches the worst case; it exploits the structure the trapdoor had to leave behind.</p>
  </details>
</section>

<section class="exhibit" id="exhibit-7" aria-labelledby="exhibit-7-title">
  <h2 id="exhibit-7-title">Exhibit 7 - Shamir's Attack: A Trapdoor from the Public Key</h2>
  <p class="objective"><strong>Goal:</strong> recover <em>a</em> trapdoor for a basic Merkle-Hellman public key from the key alone, before any message is sent, then decrypt every message with it - and see why it need not be the designer's trapdoor.</p>
  <div class="primer">
    <p class="primer-lead"><strong>In plain words.</strong> Exhibit 6 attacked one ciphertext. Adi Shamir (1982) attacked the key. The receiver reads a message by multiplying it by a secret number W modulo a secret M, which turns the public weights back into an easy superincreasing list. Shamir's observation: the designer's pair is not the only one that does this. Any pair (W, M) that turns the public weights into a superincreasing list whose total is below M works just as well, and such a pair can be computed from the public weights. Find one, and every message ever sent under that key can be read, each in a few steps.</p>
    <p class="primer-lead"><strong>How it finds one.</strong> Divide by M and think about the single number V = W/M. For each public weight the value V&middot;a_i mod 1 is a sawtooth. A working V has to sit just to the right of a tooth of <em>every</em> sawtooth at once, so the teeth of the first few sawtooths must bunch together there. Part 1 finds those bunching places (accumulation points). Part 2 looks inside each one, where every sawtooth is a straight line, solves the conditions "superincreasing, total below 1" for V exactly, and takes the simplest fraction W/M that satisfies them.</p>
  </div>
  <p class="heuristic-note" id="sh-threat"><strong>Threat model.</strong> The attacker holds the public weights and nothing else: no ciphertext, no modulus, no multiplier, no private sequence. The target is the basic single-iteration scheme of Exhibit 6, with the weights in their published order. Shamir's paper also handles a permuted order with extra work and leaves multi-iteration Merkle-Hellman open; neither is run here. <strong>Historical and broken. Do not use this for anything</strong>, and nothing here bears on ML-KEM/Kyber or any lattice standard.</p>
  <p class="heuristic-note" id="sh-substitution"><strong>One substitution, stated plainly.</strong> Shamir finds the accumulation points with Lenstra's integer programming algorithm in fixed dimension, and that is the step that makes his attack run in polynomial time. This page does <strong>not</strong> run Lenstra's algorithm. It checks every p from 0 to a_1 - 1 against the same window conditions, exactly. That scan grows exponentially with the size of a_1, so it works only because these keys are toys, and the page refuses any a_1 above 2^24. Part 2 is the paper's own: linear pieces, exact inequalities, and the smallest fraction W/M inside each piece. The time this page takes says nothing about the cost of the real attack.</p>

  <div class="controls-row">
    <button id="sh-use-ex6" type="button" class="btn" disabled>Use Exhibit 6's key</button>
    <button id="sh-use-paper" type="button" class="btn">Load the 1978 paper's n=5 key</button>
  </div>
  <div class="controls-row">
    <label>Curves l
      <select id="sh-curves">
        <option value="2">2</option>
        <option value="3">3</option>
        <option value="4">4</option>
        <option value="5" selected>5</option>
        <option value="6">6</option>
      </select>
    </label>
    <label>Abort at k points
      <select id="sh-abort">
        <option value="100" selected>100 (Shamir's example)</option>
        <option value="1000">1000</option>
      </select>
    </label>
    <button id="sh-run" type="button" class="btn" disabled>Run Shamir's Attack (public key only)</button>
  </div>
  <p class="mono" id="sh-status" role="status" aria-live="polite">No key loaded. Generate a key in Exhibit 6 and press "Use Exhibit 6's key", or load the 1978 paper's key.</p>

  <div id="sh-verdict" class="panel sh-verdict" hidden>
    <p class="sh-headline" id="sh-headline"></p>
    <ul class="sh-checks" id="sh-checks" role="list" hidden></ul>
    <p class="heuristic-note" id="sh-negative" hidden></p>
  </div>
  <pre id="sh-output" class="panel mono" tabindex="0" role="region" aria-label="Shamir attack transcript"></pre>

  <div class="sh-contrast-wrap" tabindex="0" role="region" aria-label="Shamir and Lagarias-Odlyzko compared">
    <table class="sh-contrast" id="sh-contrast">
      <caption>Two attacks on the same key: what each one needs and what it gives</caption>
      <thead>
        <tr><th scope="col">Question</th><th scope="col">Shamir (this exhibit)</th><th scope="col">Lagarias-Odlyzko (Exhibit 6)</th></tr>
      </thead>
      <tbody>
        <tr><th scope="row">What it attacks</th><td>The public key, once</td><td>One ciphertext at a time</td></tr>
        <tr><th scope="row">What it gives</th><td>A trapdoor pair (W*, M*) that decrypts every message</td><td>The bits of that one message</td></tr>
        <tr><th scope="row">Work for each further message</th><td>One multiplication mod M* and a greedy pass</td><td>A new lattice reduction</td></tr>
        <tr><th scope="row">Density</th><td>Not needed: the analysis covers each fixed ratio of modulus size to n, at a cost that grows with that ratio</td><td>Its guarantees are for low density only: below 0.645 assuming a shortest-vector oracle, and far lower for LLL itself</td></tr>
        <tr><th scope="row">On this key, just now</th><td id="sh-c-shamir">Not run yet</td><td id="sh-c-lo">Not run yet</td></tr>
      </tbody>
    </table>
  </div>

  <details class="model-note" id="sh-raw">
    <summary>Raw data of the last run (JSON)</summary>
    <pre id="sh-raw-json" class="panel mono" tabindex="0" role="region" aria-label="Shamir attack raw data, JSON"></pre>
  </details>

  <details class="selfcheck">
    <summary>Can you answer this now?</summary>
    <p>Q: On the 1978 paper's key the attack returns (W*, M*) = (611, 653), not Merkle and Hellman's own (3950, 8443). Did it fail? A: No. A trapdoor pair only has to make W*&middot;a_i mod M* superincreasing with a total below M*; then W*&middot;c mod M* is exactly the sum of the chosen transformed weights, and the greedy pass reads the bits off. The designer's pair is one such pair among several, and Shamir's algorithm looks for the one with the smallest M. Every one of the 32 messages decrypts with (611, 653). What the designer kept secret was never what protected the messages.</p>
  </details>
</section>

<section class="exhibit" id="challenges" aria-labelledby="challenges-title">
  <h2 id="challenges-title">Challenges</h2>
  <p class="objective"><strong>Goal:</strong> predict first, then check. Each challenge loads a reproducible (seeded) setup - commit to an answer out loud before you reveal it.</p>

  <div class="challenge">
    <p><strong>1. Will it swap?</strong> Load the setup. Before pressing Step, predict: does LLL's first Lovasz check at k=1 pass (advance) or fail (swap)?</p>
    <button type="button" class="btn challenge-setup" data-lab="swap-cascade">Set up this challenge</button>
    <details class="selfcheck"><summary>Reveal answer</summary><p>It swaps - repeatedly. With b1 and b2 nearly parallel and almost equal length, after size reduction b2* is much shorter than b1*, so delta*||b1*||^2 &gt; ||b2* + mu*b1*||^2 and the Lovasz condition fails. Each swap then exposes a new violation, producing a cascade until the basis is reduced.</p></details>
  </div>

  <div class="challenge">
    <p><strong>2. Delta sensitivity.</strong> The setup starts at delta=0.5. Predict whether raising delta toward 0.99 (then Reset) produces more or fewer swaps, and why.</p>
    <button type="button" class="btn challenge-setup" data-lab="delta-sensitivity">Set up this challenge</button>
    <details class="selfcheck"><summary>Reveal answer</summary><p>Higher delta is a stricter Lovasz bound, so it demands a better-ordered basis and generally triggers MORE swaps and a shorter final first vector. Lower delta (down to 0.5) accepts weaker bases, terminating faster with fewer swaps but a worse basis. Delta trades reduction quality against work.</p></details>
  </div>

  <div class="challenge">
    <p><strong>3. Same lattice, ugly basis.</strong> In Exhibit 1, find a basis that generates the same lattice as the current one but looks much worse (longer, more skewed vectors). What operation guarantees you stay on the same lattice?</p>
    <button type="button" class="btn challenge-setup" data-lab="swap-cascade">Jump to Exhibit 1 idea</button>
    <details class="selfcheck"><summary>Reveal answer</summary><p>Apply any unimodular transform - e.g. b2 &lt;- b2 + k*b1 for an integer k (the "Same lattice, different basis" button does exactly this). Adding an integer multiple of one basis vector to another, or swapping them, has determinant +-1, so the lattice (and its determinant) is unchanged while the vectors get longer and more skewed.</p></details>
  </div>

  <div class="challenge">
    <p><strong>4. Read the embedding vector.</strong> Run the toy LWE setup and attack. In the printed short vector, identify which coordinates are the secret block, which are the error block, and what the final coordinate means.</p>
    <button type="button" class="btn challenge-setup" data-lab="toy-lwe-success">Set up this challenge</button>
    <details class="selfcheck"><summary>Reveal answer</summary><p>The vector is (-s, e, +-1) over [n secret coords | m error coords | 1 embed coord]. The first n entries are the secret (negated by the sign of the last coordinate); the next m are the LWE errors; the final +-1 is the embedding coordinate that anchors the shift. The app prints exactly this decomposition under "Structure (-s, e, +-1)".</p></details>
  </div>

  <div class="challenge">
    <p><strong>5. Break it until it breaks.</strong> Starting from the toy success setup, raise sigma and/or n until the lattice attack fails (not the brute-force baseline). Which parameter degrades the attack fastest, and why?</p>
    <button type="button" class="btn challenge-setup" data-lab="toy-lwe-success">Set up this challenge</button>
    <details class="selfcheck"><summary>Reveal answer</summary><p>Raising sigma shrinks the gap between the target vector (-s, e, 1) and ordinary lattice vectors, so reduction stops isolating it - the norm-gap meter falls and "Lattice attack result" flips to FAILED. Raising n both enlarges the embedding and raises the beta needed. Noise (sigma) usually bites fastest at fixed small n because it directly lengthens the target vector relative to q.</p></details>
  </div>

  <div class="challenge">
    <p><strong>6. BKZ-2 vs BKZ-6.</strong> Load the BKZ setup (seeded) and run the attack at beta=6. Then set beta=2 and run it again on the same instance. Compare the result, the block improvements and the norm.</p>
    <button type="button" class="btn challenge-setup" data-lab="bkz-helps">Set up this challenge</button>
    <details class="selfcheck"><summary>Reveal answer</summary><p>Both runs attack the same instance. With beta=2 (plain LLL) the attack fails: the vector it reports has norm about 15.4 and is not the secret. BKZ-6 improves 3 blocks and reaches the target vector, norm about 7.9, so the secret is read off exactly. On easier instances LLL already succeeds and BKZ adds nothing.</p></details>
  </div>
</section>

</main>

`;

function byId<T extends HTMLElement>(id: string): T {
  const el = document.getElementById(id) as T | null;
  if (!el) throw new Error(`Missing element: ${id}`);
  return el;
}

function clamp(v: number, lo: number, hi: number): number {
  return Math.max(lo, Math.min(hi, v));
}

function vec2FromPolar(angleDeg: number, len: number): Vec {
  const rad = (angleDeg * Math.PI) / 180;
  return [len * Math.cos(rad), len * Math.sin(rad)];
}

function randInt(min: number, max: number): number {
  return randomIntInclusive(min, max);
}

function determinant2(b1: Vec, b2: Vec): number {
  return b1[0] * b2[1] - b1[1] * b2[0];
}

function drawAxes(ctx: CanvasRenderingContext2D, w: number, h: number): void {
  ctx.strokeStyle = '#334';
  ctx.lineWidth = 1;
  ctx.beginPath();
  ctx.moveTo(w / 2, 0);
  ctx.lineTo(w / 2, h);
  ctx.moveTo(0, h / 2);
  ctx.lineTo(w, h / 2);
  ctx.stroke();
}

function drawArrow(
  ctx: CanvasRenderingContext2D,
  origin: Vec,
  tip: Vec,
  color: string,
  dashed = false,
  width = 2,
): void {
  ctx.save();
  if (dashed) ctx.setLineDash([6, 4]);
  ctx.strokeStyle = color;
  ctx.fillStyle = color;
  ctx.lineWidth = width;
  ctx.beginPath();
  ctx.moveTo(origin[0], origin[1]);
  ctx.lineTo(tip[0], tip[1]);
  ctx.stroke();

  const ang = Math.atan2(tip[1] - origin[1], tip[0] - origin[0]);
  const ah = 8;
  ctx.beginPath();
  ctx.moveTo(tip[0], tip[1]);
  ctx.lineTo(tip[0] - ah * Math.cos(ang - 0.3), tip[1] - ah * Math.sin(ang - 0.3));
  ctx.lineTo(tip[0] - ah * Math.cos(ang + 0.3), tip[1] - ah * Math.sin(ang + 0.3));
  ctx.closePath();
  ctx.fill();
  ctx.restore();
}

function project(v: Vec): Vec {
  if (v.length === 2) return [v[0], v[1]];
  const x = v[0] - 0.45 * v[2];
  const y = v[1] - 0.25 * v[2];
  return [x, y];
}

function drawBasisScene(
  canvas: HTMLCanvasElement,
  original: Basis,
  current: Basis,
  gso?: Vec[],
  label?: string,
): void {
  const ctx = canvas.getContext('2d');
  if (!ctx) return;
  ctx.clearRect(0, 0, canvas.width, canvas.height);
  drawAxes(ctx, canvas.width, canvas.height);

  const center: Vec = [canvas.width / 2, canvas.height / 2];
  const scale = 22;

  const b1 = project(current[0]);
  const b2 = project(current[1]);
  for (let a = -5; a <= 5; a += 1) {
    for (let b = -5; b <= 5; b += 1) {
      const p: Vec = [
        center[0] + scale * (a * b1[0] + b * b2[0]),
        center[1] - scale * (a * b1[1] + b * b2[1]),
      ];
      ctx.fillStyle = '#1a3a6a';
      ctx.beginPath();
      ctx.arc(p[0], p[1], 2, 0, 2 * Math.PI);
      ctx.fill();
    }
  }

  ctx.fillStyle = '#ffd700';
  ctx.beginPath();
  ctx.arc(center[0], center[1], 4, 0, 2 * Math.PI);
  ctx.fill();

  for (const v of original) {
    const p = project(v);
    drawArrow(ctx, center, [center[0] + scale * p[0], center[1] - scale * p[1]], '#ff3366', false, 2);
  }
  for (const v of current) {
    const p = project(v);
    drawArrow(ctx, center, [center[0] + scale * p[0], center[1] - scale * p[1]], '#00ff88', false, 3);
  }
  if (gso) {
    for (const v of gso) {
      const p = project(v);
      drawArrow(ctx, center, [center[0] + scale * p[0], center[1] - scale * p[1]], '#00d4ff', true, 2);
    }
  }

  if (label) {
    ctx.fillStyle = '#ddd';
    ctx.font = '13px "JetBrains Mono", monospace';
    ctx.fillText(label, 10, 20);
  }
}

const b1Angle = byId<HTMLInputElement>('b1-angle');
const b1Len = byId<HTMLInputElement>('b1-len');
const b2Angle = byId<HTMLInputElement>('b2-angle');
const b2Len = byId<HTMLInputElement>('b2-len');
const detLabel = byId<HTMLParagraphElement>('det-label');
const sameLatticeLabel = byId<HTMLParagraphElement>('same-lattice-label');
const sameLatticeButton = byId<HTMLButtonElement>('same-lattice-btn');
const latticeCanvas = byId<HTMLCanvasElement>('lattice-canvas');
let latticeBasis: Basis = [vec2FromPolar(25, 5), vec2FromPolar(95, 4)];
let hasSameLatticeVerdict = false;

function updateSliderAria(el: HTMLInputElement, label: string): void {
  el.setAttribute('aria-valuenow', el.value);
  el.setAttribute('aria-valuetext', `${label} ${el.value}`);
}

function bindRangeAria(el: HTMLInputElement, label: string): void {
  const update = () => updateSliderAria(el, label);
  el.addEventListener('input', update);
  update();
}

function renderEx1(inputsChanged = false): void {
  latticeBasis = [
    vec2FromPolar(Number(b1Angle.value), Number(b1Len.value)),
    vec2FromPolar(Number(b2Angle.value), Number(b2Len.value)),
  ];
  const det = Math.abs(determinant2(latticeBasis[0], latticeBasis[1]));
  const isDegenerate = det < 1e-9;
  const previousWasVerdict = hasSameLatticeVerdict;
  if (inputsChanged) hasSameLatticeVerdict = false;
  sameLatticeButton.disabled = isDegenerate;
  if (isDegenerate) {
    sameLatticeLabel.textContent = 'These collinear vectors do not form a rank-2 lattice basis. Move an angle before applying a basis change.';
  } else if (inputsChanged && previousWasVerdict) {
    sameLatticeLabel.textContent = 'Basis changed. Previous same-lattice comparison retired.';
  } else if (sameLatticeLabel.textContent?.startsWith('These collinear vectors')) {
    sameLatticeLabel.textContent = '';
  }
  detLabel.textContent = `det(Lambda) = ${det.toFixed(3)}`;
  latticeCanvas.setAttribute('aria-label', `Lattice canvas with determinant ${det.toFixed(3)}`);
  drawBasisScene(latticeCanvas, latticeBasis, latticeBasis, undefined, 'Original basis in red');
  updateSliderAria(b1Angle, 'b1 angle');
  updateSliderAria(b1Len, 'b1 length');
  updateSliderAria(b2Angle, 'b2 angle');
  updateSliderAria(b2Len, 'b2 length');
}

[b1Angle, b1Len, b2Angle, b2Len].forEach((el) =>
  el.addEventListener('input', () => renderEx1(true)),
);
bindRangeAria(b1Angle, 'b1 angle');
bindRangeAria(b1Len, 'b1 length');
bindRangeAria(b2Angle, 'b2 angle');
bindRangeAria(b2Len, 'b2 length');

const unimodularChoices = [
  [
    [1, 1],
    [0, 1],
  ],
  [
    [1, 0],
    [1, 1],
  ],
  [
    [1, -1],
    [0, 1],
  ],
  [
    [0, 1],
    [1, 0],
  ],
  [
    [-1, 0],
    [0, 1],
  ],
] as const;

function bindTipToggle(buttonId: string, tipId: string): void {
  const btn = byId<HTMLButtonElement>(buttonId);
  const tip = byId<HTMLElement>(tipId);
  btn.addEventListener('click', () => {
    const hidden = tip.hasAttribute('hidden');
    if (hidden) tip.removeAttribute('hidden');
    else tip.setAttribute('hidden', '');
    btn.setAttribute('aria-expanded', hidden ? 'true' : 'false');
  });
  btn.setAttribute('aria-expanded', 'false');
}

bindTipToggle('det-help', 'det-tip');
bindTipToggle('beta-help', 'beta-tip');

sameLatticeButton.addEventListener('click', () => {
  if (sameLatticeButton.disabled) return;
  const t = unimodularChoices[randInt(0, unimodularChoices.length - 1)]!;
  const b1 = latticeBasis[0];
  const b2 = latticeBasis[1];
  const nb1: Vec = [t[0][0] * b1[0] + t[0][1] * b2[0], t[0][0] * b1[1] + t[0][1] * b2[1]];
  const nb2: Vec = [t[1][0] * b1[0] + t[1][1] * b2[0], t[1][0] * b1[1] + t[1][1] * b2[1]];
  drawBasisScene(latticeCanvas, [nb1, nb2], [nb1, nb2], undefined, 'Same lattice. Same det. Uglier basis.');
  sameLatticeLabel.textContent = 'Same lattice. Same det. Uglier basis.';
  hasSameLatticeVerdict = true;
});

const gsoInputs = ['gso-a11', 'gso-a12', 'gso-a21', 'gso-a22'].map((id) => byId<HTMLInputElement>(id));
const gsoNext = byId<HTMLButtonElement>('gso-next');
const gsoText = byId<HTMLPreElement>('gso-text');
const gsoCanvas = byId<HTMLCanvasElement>('gso-canvas');
let gsoStep = 0;

function readGsoBasis(): Basis {
  const a11 = Number(gsoInputs[0].value);
  const a12 = Number(gsoInputs[1].value);
  const a21 = Number(gsoInputs[2].value);
  const a22 = Number(gsoInputs[3].value);
  return [
    [a11, a12],
    [a21, a22],
  ];
}

function renderEx2(): void {
  const basis = readGsoBasis();
  const { gso, mu } = gramSchmidt(basis);
  const mu21 = mu[1][0];
  const lhs = 0.75 * dot(gso[0], gso[0]);
  const rhs = dot([gso[1][0] + mu21 * gso[0][0], gso[1][1] + mu21 * gso[0][1]], [gso[1][0] + mu21 * gso[0][0], gso[1][1] + mu21 * gso[0][1]]);
  const lovaszOk = lhs <= rhs;

  let text = '';
  if (gsoStep === 0) {
    text = `Step 1\nb1~ = [${gso[0].map((x) => x.toFixed(3)).join(', ')}]\n||b1~|| = ${norm(gso[0]).toFixed(3)}`;
  } else if (gsoStep === 1) {
    text = [
      'Step 2',
      `mu21 = ${mu21.toFixed(6)}`,
      `b2~ = [${gso[1].map((x) => x.toFixed(3)).join(', ')}]`,
      `||b2~|| = ${norm(gso[1]).toFixed(3)}`,
    ].join('\n');
  } else {
    text = [
      'Step 3 - Lovasz check',
      `0.75 * ||b1~||^2 = ${lhs.toFixed(4)}`,
      `||b2~ + mu21*b1~||^2 = ${rhs.toFixed(4)}`,
      lovaszOk ? 'Condition holds: advance.' : 'Condition fails: swap needed.',
    ].join('\n');
  }
  gsoText.textContent = text;
  drawBasisScene(gsoCanvas, basis, basis, gso, lovaszOk ? 'Lovasz pass' : 'Lovasz fail');
}

gsoNext.addEventListener('click', () => {
  gsoStep = (gsoStep + 1) % 3;
  renderEx2();
});
gsoInputs.forEach((i) => i.addEventListener('input', () => {
  gsoStep = 0;
  renderEx2();
}));

const lllDim = byId<HTMLSelectElement>('lll-dim');
const lllDelta = byId<HTMLInputElement>('lll-delta');
const lllMatrix = byId<HTMLTextAreaElement>('lll-matrix');
const lllLog = byId<HTMLDivElement>('lll-log');
const lllMetrics = byId<HTMLPreElement>('lll-metrics');
const lllCanvas = byId<HTMLCanvasElement>('lll-canvas');
const defectCanvas = byId<HTMLCanvasElement>('defect-chart');
let lllSteps = lllReduce([
  [19, 2],
  [7, 1],
]).steps;
let lllCursor = 0;
let lllAutoTimer: number | null = null;
let lllOriginal: Basis = [
  [19, 2],
  [7, 1],
];

function parseMatrix(text: string): Basis {
  const rows = text
    .trim()
    .split('\n')
    .map((row) => row.trim())
    .filter((row) => row.length > 0)
    .map((row) => row.split(/\s+/).map((x) => Number(x)));
  if (rows.length === 0) throw new Error('Empty matrix');
  const n = rows.length;
  if (!rows.every((r) => r.length === n)) throw new Error('Matrix must be square');
  if (!rows.every((r) => r.every((x) => Number.isFinite(x) && Number.isInteger(x)))) {
    throw new Error('Matrix values must be integers');
  }
  return rows;
}

function setPreset(name: string): void {
  if (name === 'random2d') {
    lllDim.value = '2';
    lllMatrix.value = `${randInt(8, 30)} ${randInt(1, 7)}\n${randInt(3, 12)} ${randInt(1, 5)}`;
  } else if (name === 'classic') {
    lllDim.value = '2';
    lllMatrix.value = '19 2\n7 1';
  } else if (name === 'near') {
    lllDim.value = '2';
    lllMatrix.value = '10 0\n1 9';
  } else if (name === 'challenge3d') {
    lllDim.value = '3';
    lllMatrix.value = '19 2 3\n7 1 6\n2 9 5';
  } else {
    lllDim.value = '3';
    lllMatrix.value = '71 0 0\n17 1 0\n63 0 1';
  }
  resetLLL();
}

function drawDefectChart(values: number[]): void {
  const ctx = defectCanvas.getContext('2d');
  if (!ctx) return;
  ctx.clearRect(0, 0, defectCanvas.width, defectCanvas.height);
  if (values.length === 0) return;
  const finite = values.filter((v) => Number.isFinite(v));
  if (finite.length === 0) return;
  const minV = Math.min(...finite);
  const maxV = Math.max(...finite);
  const span = Math.max(maxV - minV, 1e-9);
  ctx.strokeStyle = '#00d4ff';
  ctx.lineWidth = 2;
  ctx.beginPath();
  values.forEach((v, i) => {
    const x = (i / Math.max(values.length - 1, 1)) * (defectCanvas.width - 20) + 10;
    const y = defectCanvas.height - 10 - ((v - minV) / span) * (defectCanvas.height - 20);
    if (i === 0) ctx.moveTo(x, y);
    else ctx.lineTo(x, y);
  });
  ctx.stroke();
}

const prefersReducedMotion =
  typeof window.matchMedia === 'function' &&
  window.matchMedia('(prefers-reduced-motion: reduce)').matches;
let lllAnimFrame: number | null = null;

/**
 * Tween the green (current) basis from `from` to `to` so the learner literally
 * watches the vectors shrink and re-order during a size-reduce or swap, instead
 * of them teleporting. Purely cosmetic: the underlying integer basis is never
 * interpolated, only the drawn arrows, so no crypto is faked.
 */
function animateBasisTransition(
  from: Basis,
  to: Basis,
  gsoTo: Vec[],
  label: string,
): void {
  if (lllAnimFrame !== null) {
    window.cancelAnimationFrame(lllAnimFrame);
    lllAnimFrame = null;
  }
  if (prefersReducedMotion || from.length !== to.length) {
    drawBasisScene(lllCanvas, lllOriginal, to, gsoTo, label);
    return;
  }
  const dim = to[0].length;
  const start = performance.now();
  const duration = 320;
  const tick = (now: number): void => {
    const raw = Math.min(1, (now - start) / duration);
    const t = raw < 0.5 ? 2 * raw * raw : 1 - Math.pow(-2 * raw + 2, 2) / 2; // ease-in-out
    const lerped: Basis = to.map((toVec, i) => {
      const fromVec = from[i] ?? toVec;
      const out = new Array<number>(dim);
      for (let c = 0; c < dim; c += 1) {
        out[c] = fromVec[c] + (toVec[c] - fromVec[c]) * t;
      }
      return out;
    });
    // GSO directions only make sense at the settled basis, so fade them in near
    // the end rather than interpolating an intermediate orthogonalization.
    drawBasisScene(lllCanvas, lllOriginal, lerped, raw > 0.75 ? gsoTo : undefined, label);
    if (raw < 1) {
      lllAnimFrame = window.requestAnimationFrame(tick);
    } else {
      lllAnimFrame = null;
      drawBasisScene(lllCanvas, lllOriginal, to, gsoTo, label);
    }
  };
  lllAnimFrame = window.requestAnimationFrame(tick);
}

function renderLLLState(animate = false): void {
  const step = lllSteps[Math.min(lllCursor, lllSteps.length - 1)]!;
  if (animate && step.before.length === step.after.length) {
    animateBasisTransition(step.before, step.after, step.gsoAfter, step.description);
  } else {
    drawBasisScene(lllCanvas, lllOriginal, step.after, step.gsoAfter, step.description);
  }

  lllLog.textContent = lllSteps
    .slice(0, lllCursor + 1)
    .map((s, idx) => `${idx + 1}. ${s.description}`)
    .join('\n');

  const initial = orthogonalityDefect(lllOriginal);
  const current = orthogonalityDefect(step.after);
  const shortest = shortestVectorInBasis(step.after);
  const defects = lllSteps.slice(0, lllCursor + 1).map((s) => orthogonalityDefect(s.after));
  drawDefectChart(defects);

  // The invariant, made visible: det of the lattice is unchanged and the running
  // transform U (with reducedBasis = U * original) is unimodular at every step.
  const detOriginal = Math.abs(determinant(lllOriginal));
  const detNow = Math.abs(determinant(step.after));
  const detU = Math.round(determinant(step.transformAfter));
  const uRows = step.transformAfter.map((r) => `[${r.join(', ')}]`).join('  ');

  lllMetrics.textContent = [
    `Orthogonality defect: ${initial.toFixed(4)} -> ${current.toFixed(4)}`,
    `Basis norms: [${step.after.map((v) => norm(v).toFixed(3)).join(', ')}]`,
    `GSO norms: [${step.gsoAfter.map((v) => norm(v).toFixed(3)).join(', ')}]`,
    `Swap count: ${lllSteps.filter((s) => s.type === 'swap').length}`,
    `Step count: ${lllCursor + 1} / ${lllSteps.length}`,
    `Shortest basis vector: [${shortest.join(', ')}], norm=${norm(shortest).toFixed(4)}`,
    `Lattice det |det B|: ${detOriginal.toFixed(3)} -> ${detNow.toFixed(3)} (floating-point display rounded to three decimals)`,
    `Transform U (reduced = U x original), det(U)=${detU} ${Math.abs(detU) === 1 ? '(unimodular)' : ''}`,
    `U = ${uRows}`,
  ].join('\n');
}

function resetLLL(): void {
  try {
    if (lllAutoTimer !== null) {
      window.clearInterval(lllAutoTimer);
      lllAutoTimer = null;
    }
    lllOriginal = parseMatrix(lllMatrix.value);
    const delta = Number(lllDelta.value);
    lllSteps = lllReduce(lllOriginal, delta).steps;
    lllCursor = 0;
    renderLLLState();
  } catch (err) {
    lllLog.textContent = `Input error: ${(err as Error).message}`;
  }
}

byId<HTMLButtonElement>('lll-step').addEventListener('click', () => {
  if (lllCursor < lllSteps.length - 1) {
    lllCursor += 1;
    renderLLLState(true);
  }
});

byId<HTMLButtonElement>('lll-auto').addEventListener('click', () => {
  if (lllAutoTimer !== null) {
    window.clearInterval(lllAutoTimer);
    lllAutoTimer = null;
    return;
  }
  lllAutoTimer = window.setInterval(() => {
    if (lllCursor >= lllSteps.length - 1) {
      if (lllAutoTimer !== null) window.clearInterval(lllAutoTimer);
      lllAutoTimer = null;
      return;
    }
    lllCursor += 1;
    renderLLLState(true);
  }, 500);
});

byId<HTMLButtonElement>('lll-reset').addEventListener('click', resetLLL);
lllDelta.addEventListener('input', () => {
  updateSliderAria(lllDelta, 'delta');
});
bindRangeAria(lllDelta, 'delta');
lllDim.addEventListener('change', () => {
  if (lllDim.value === '2') {
    lllMatrix.value = '19 2\n7 1';
  } else {
    lllMatrix.value = '19 2 3\n7 1 6\n2 9 5';
  }
  resetLLL();
});

document.querySelectorAll<HTMLButtonElement>('.preset').forEach((btn) => {
  btn.addEventListener('click', () => setPreset(btn.dataset.preset ?? 'classic'));
});

const lweN = byId<HTMLInputElement>('lwe-n');
const lweQ = byId<HTMLInputElement>('lwe-q');
const lweSigma = byId<HTMLInputElement>('lwe-sigma');
const lweBeta = byId<HTMLInputElement>('lwe-beta');
const lweOutput = byId<HTMLPreElement>('lwe-output');
const lweProgress = byId<HTMLProgressElement>('lwe-progress');
const lweMeterText = byId<HTMLDivElement>('lwe-meter-text');
const lweMeterFill = byId<HTMLDivElement>('lwe-meter-fill');
const embedGrid = byId<HTMLTableElement>('embed-grid');
const embedTitleHint = document.querySelector<HTMLSpanElement>('.embed-hint');
const embedCollapseBtn = byId<HTMLButtonElement>('embed-collapse');
// Keep the parameters the instance was generated with. The attack must use these,
// not the live slider values -- moving a slider after Generate would otherwise
// build the embedding with a mismatched q/n while b still encodes the old ones,
// silently breaking (or falsifying) recovery.
type LWEInstance = Awaited<ReturnType<typeof generateLWE>> & {
  n: number;
  q: number;
  sigma: number;
};
let lweInstance: LWEInstance | null = null;

function updateLWEMeter(
  score: number,
  message: string,
  color: 'good' | 'warn' | 'bad',
): void {
  const clamped = clamp(score, 0, 100);
  lweMeterFill.style.width = `${clamped.toFixed(1)}%`;
  if (color === 'good') {
    lweMeterFill.style.background = 'linear-gradient(90deg, #00ff88, #66ffb5)';
  } else if (color === 'warn') {
    lweMeterFill.style.background = 'linear-gradient(90deg, #ffaa00, #ffd166)';
  } else {
    lweMeterFill.style.background = 'linear-gradient(90deg, #ff3366, #ff6b8f)';
  }
  lweMeterText.textContent = `Norm-gap confidence: ${clamped.toFixed(1)}% - ${message}`;
}

// ---- Exhibit 4 embedding block visualization + cancellation animation ----
// State captured at Generate time so the "show the short vector emerge" button
// can replay the exact bottom-row minus sum(s_i * row_i) cancellation on the
// same instance the attack ran on. Nothing here is faked: the collapsed row is
// recomputed from the real rows and the real (hidden) secret, and it must equal
// (-s, e, +-1) for a correctly built embedding.
interface EmbedVizState {
  n: number;
  m: number;
  q: number;
  lattice: number[][];
  secret: number[];
}
let embedVizState: EmbedVizState | null = null;

function centeredModDisplay(x: number, q: number): number {
  const r = ((x % q) + q) % q;
  return r > q / 2 ? r - q : r;
}

function blockClassForCol(col: number, n: number, m: number): string {
  if (col < n) return 'blk-secret';
  if (col < n + m) return 'blk-error';
  return 'blk-embed';
}

function renderEmbedGrid(state: EmbedVizState): void {
  const { n, m, lattice } = state;
  const dim = n + m + 1;
  // Cap displayed columns so a large instance stays readable; keep first secret
  // cols, a slice of error cols, and the embed col, with an ellipsis marker.
  const maxCols = 12;
  const colIdx: number[] = [];
  if (dim <= maxCols) {
    for (let c = 0; c < dim; c += 1) colIdx.push(c);
  } else {
    for (let c = 0; c < Math.min(n, 5); c += 1) colIdx.push(c);
    colIdx.push(-1); // ellipsis
    for (let c = n; c < n + Math.min(m, 4); c += 1) colIdx.push(c);
    if (n + Math.min(m, 4) < n + m) colIdx.push(-1);
    colIdx.push(dim - 1);
  }

  const headParts = colIdx.map((c) => {
    if (c === -1) return '<th class="blk-ellipsis" scope="col">…</th>';
    const cls = blockClassForCol(c, n, m);
    let name: string;
    if (c < n) name = `s${c + 1}`;
    else if (c < n + m) name = `e${c - n + 1}`;
    else name = 'k';
    return `<th class="${cls}" scope="col">${name}</th>`;
  });
  const thead = `<thead><tr><th scope="col" class="embed-rowlabel">row</th>${headParts.join('')}</tr></thead>`;

  const rowLabel = (r: number): string => {
    if (r < n) return `b${r + 1}`;
    if (r < n + m) return `q${r - n + 1}`;
    return 'target';
  };
  const rowClass = (r: number): string => (r === dim - 1 ? 'embed-targetrow' : '');

  const bodyRows = lattice
    .map((row, r) => {
      const cells = colIdx
        .map((c) => {
          if (c === -1) return '<td class="blk-ellipsis">…</td>';
          const cls = blockClassForCol(c, n, m);
          return `<td class="${cls}" data-col="${c}">${row[c]}</td>`;
        })
        .join('');
      return `<tr class="${rowClass(r)}" data-row="${r}"><th scope="row" class="embed-rowlabel">${rowLabel(r)}</th>${cells}</tr>`;
    })
    .join('');

  embedGrid.innerHTML = `${thead}<tbody id="embed-tbody">${bodyRows}</tbody>`;
  embedGrid.dataset.cols = colIdx.join(',');
}

/**
 * Replay the cancellation that surfaces the short vector. We start from a copy of
 * the target row [0 | b | 1], then subtract s_i * row_i one secret index at a
 * time, re-rendering a "= (running result)" row so the learner watches the error
 * block reduce mod q and the secret block fill with -s_i. The final row must be
 * (-s, e, +-1); we verify that against the honest error before celebrating.
 */
async function animateEmbeddingCollapse(state: EmbedVizState): Promise<void> {
  const { n, m, q, lattice, secret } = state;
  const dim = n + m + 1;
  const colIdx = (embedGrid.dataset.cols ?? '')
    .split(',')
    .map((x) => Number(x));

  const target = lattice[dim - 1].slice();
  const running = target.slice();

  const tbody = document.getElementById('embed-tbody');
  if (!tbody) return;

  // Insert a live "result" row under the table if not present.
  let resultRow = document.getElementById('embed-result-row') as HTMLTableRowElement | null;
  const buildResultCells = (vals: number[], highlightSecret: boolean): string =>
    colIdx
      .map((c) => {
        if (c === -1) return '<td class="blk-ellipsis">…</td>';
        const base = blockClassForCol(c, n, m);
        const disp = c >= n && c < n + m ? centeredModDisplay(vals[c], q) : vals[c];
        const hot = highlightSecret && c < n ? ' emerge-hot' : '';
        return `<td class="${base}${hot}" data-col="${c}">${disp}</td>`;
      })
      .join('');

  const renderResult = (vals: number[], label: string, done: boolean): void => {
    const cells = buildResultCells(vals, done);
    const cls = done ? 'embed-resultrow embed-resultrow-done' : 'embed-resultrow';
    const html = `<tr id="embed-result-row" class="${cls}"><th scope="row" class="embed-rowlabel">${label}</th>${cells}</tr>`;
    if (resultRow) {
      resultRow.outerHTML = html;
    } else {
      tbody.insertAdjacentHTML('beforeend', html);
    }
    resultRow = document.getElementById('embed-result-row') as HTMLTableRowElement | null;
  };

  const wait = (ms: number) =>
    new Promise<void>((res) => window.setTimeout(res, prefersReducedMotion ? 0 : ms));

  embedCollapseBtn.disabled = true;
  renderResult(running, 'target', false);
  await wait(450);

  for (let i = 0; i < n; i += 1) {
    // running <- running - s_i * row_i  (row_i is lattice row i)
    for (let c = 0; c < dim; c += 1) {
      running[c] -= secret[i] * lattice[i][c];
    }
    // Highlight the row being subtracted.
    const src = tbody.querySelector(`tr[data-row="${i}"]`);
    src?.classList.add('embed-subtracting');
    renderResult(running, `- ${secret[i]}·b${i + 1}`, false);
    await wait(prefersReducedMotion ? 0 : 520);
    src?.classList.remove('embed-subtracting');
  }

  // Verify the collapse produced (-s, e, +-1) before labelling it as such.
  const embedCoord = running[dim - 1];
  const secretBlockOk = secret.every((s, i) => running[i] === -s);
  const errorBlock = running.slice(n, n + m).map((x) => centeredModDisplay(x, q));
  const label = secretBlockOk && Math.abs(embedCoord) === 1 ? '(-s, e, +1)' : '= result';
  renderResult(running, label, true);
  embedCollapseBtn.disabled = false;

  // Void the unused var lint by referencing errorBlock in a title update.
  const hint = embedTitleHint;
  if (hint) {
    hint.textContent = secretBlockOk
      ? ` collapsed: secret block is -s, error block is e = [${errorBlock.join(', ')}]`
      : ' (collapse did not match -s; check parameters)';
  }
}

function estimateTargetNorm(n: number, m: number, sigma: number): number {
  // The target short vector is (-s, e, 1). generateLWE draws each secret
  // coordinate uniformly from {0..4}, so E[s_i^2] = (0+1+4+9+16)/5 = 6; the
  // secret block contributes ~6n, not n. Using n here made the gap meter
  // systematically pessimistic.
  const secretEnergy = 6 * n;
  return Math.sqrt(secretEnergy + m * sigma * sigma + 1);
}

function scoreFromNormGap(shortNorm: number | null, targetNorm: number): number {
  if (shortNorm === null || !Number.isFinite(shortNorm) || targetNorm <= 0) {
    return 0;
  }
  const gap = shortNorm / targetNorm;
  if (!Number.isFinite(gap) || gap <= 1) {
    return 100;
  }
  const decay = 18;
  const score = 100 * Math.exp(-(gap - 1) / decay);
  return clamp(score, 0, 100);
}

function summarizeBKZImpact(
  tours: number,
  improvements: number,
  latticeOk: boolean,
  lllAlreadyExposed: boolean,
  recoverMethod: 'short-vector' | 'bruteforce' | 'none',
): string {
  const work =
    improvements === 0
      ? 'BKZ found no block to improve'
      : `BKZ improved ${improvements} block(s) over ${tours} tour(s)`;
  if (latticeOk) {
    return lllAlreadyExposed
      ? `Why this tour mattered: ${work}. Plain LLL runs first, and its basis already held the target vector (-s, e, +-1). This run does not show BKZ beating LLL.`
      : `Why this tour mattered: ${work}. Plain LLL alone did not expose (-s, e, +-1) on this instance. The BKZ basis does.`;
  }
  const link = improvements === 0 ? 'and' : 'but';
  if (recoverMethod === 'bruteforce') {
    return `Why this tour mattered: ${work}, ${link} the reduced basis did not expose (-s, e, +-1). The recovered vector came from exhaustive search, not from BKZ.`;
  }
  return `Why this tour mattered: ${work}, ${link} the reduced basis did not expose (-s, e, +-1).`;
}

function fmtMatrix(m: number[][], maxRows = 6): string {
  const rows = m.slice(0, maxRows).map((r) => `  [${r.join(', ')}]`);
  if (m.length > maxRows) rows.push('  ...');
  return rows.join('\n');
}

byId<HTMLButtonElement>('lwe-generate').addEventListener('click', async () => {
  const n = Number(lweN.value);
  const q = Number(lweQ.value);
  const sigma = Number(lweSigma.value);
  updateSliderAria(lweN, 'n');
  updateSliderAria(lweQ, 'q');
  updateSliderAria(lweSigma, 'sigma');
  updateSliderAria(lweBeta, 'beta');
  lweProgress.value = 15;
  // When a seed is active, rewind the deterministic stream before generating so
  // the same seed + parameters always reproduce the exact same instance.
  const seed = getSeed();
  if (seed !== null) setSeed(seed);
  lweInstance = { ...(await generateLWE(n, q, sigma)), n, q, sigma };
  lweProgress.value = 35;
  const m = lweInstance.A.length;
  const lattice = buildLWELattice(lweInstance.A, lweInstance.b, q);
  lweOutput.textContent = [
    'Toy distribution: each secret coefficient is uniform in {0,1,2,3,4}; noise is round(N(0, sigma^2)).',
    `Secret s = [${lweInstance.secret.join(', ')}]`,
    `Samples m = ${m}`,
    `A (${m}x${n}):`,
    fmtMatrix(lweInstance.A, 5),
    `b = [${lweInstance.b.join(', ')}]`,
    `hidden errors e = [${lweInstance.errors.join(', ')}]`,
    `Embedding lattice (${lattice.length}x${lattice[0].length}):`,
    fmtMatrix(lattice, 5),
  ].join('\n');
  updateLWEMeter(0, 'instance generated, run attack to measure gap.', 'warn');
  // Populate the color-coded block visualization from this exact instance.
  embedVizState = { n, m, q, lattice, secret: lweInstance.secret.slice() };
  renderEmbedGrid(embedVizState);
  embedCollapseBtn.disabled = false;
  if (embedTitleHint) {
    embedTitleHint.textContent = ` (${lattice.length}x${lattice[0].length}; press "Show the short vector emerge")`;
  }
  lweProgress.value = 40;
});

embedCollapseBtn.addEventListener('click', () => {
  if (embedVizState) {
    void animateEmbeddingCollapse(embedVizState);
  }
});

byId<HTMLButtonElement>('lwe-attack').addEventListener('click', () => {
  if (!lweInstance) {
    lweOutput.textContent = 'Generate an LWE instance first.';
    return;
  }
  try {
    // n/q/sigma come from the generated instance, not the live sliders -- see the
    // LWEInstance note. beta is the one genuine attack-time choice, so read it live.
    const { n, q, sigma } = lweInstance;
    const beta = Number(lweBeta.value);
    lweProgress.value = 55;
    const lattice = buildLWELattice(lweInstance.A, lweInstance.b, q);
    const reduction =
      beta > 2
        ? bkzReduce(lattice, beta)
        : {
            reducedBasis: lllReduce(lattice).reducedBasis,
            tours: 0,
            improvements: 0,
            blockImprovements: [],
            tourLogs: [],
          };
    lweProgress.value = 80;
    // Recover from the SAME basis we just reduced and report, so the beta slider
    // genuinely drives the attack instead of a hidden second reduction.
    const result =
      n >= 20
        ? { success: false, latticeSuccess: false, recovered: null, shortVec: null, recoverMethod: 'none' as const }
        : recoverFromReducedBasis(reduction.reducedBasis, lweInstance.A, lweInstance.b, q, n, sigma);
    const ok = result.success && result.recovered !== null;
    const shortNorm = result.shortVec ? norm(result.shortVec) : null;
    const targetNorm = estimateTargetNorm(n, lweInstance.A.length, sigma);
    const gapScore = scoreFromNormGap(shortNorm, targetNorm);
    const reductionLabel = beta === 2 ? 'LLL (beta=2 convention)' : `toy unprojected BKZ-${beta}`;
    lweOutput.textContent += `\n\nRunning ${reductionLabel} on ${lattice.length}-dim lattice...`;
    lweOutput.textContent += `\nTours: ${reduction.tours}, improvements: ${reduction.improvements}`;
    if (reduction.tourLogs.length > 0) {
      lweOutput.textContent += '\nTour log:';
      for (const t of reduction.tourLogs) {
        lweOutput.textContent += `\n  tour ${t.tour}: ${t.improvementsInTour} improvements${t.converged ? ' (converged)' : ''}`;
      }
    }
    if (reduction.blockImprovements.length > 0) {
      lweOutput.textContent += '\nBlock improvements:';
      for (const imp of reduction.blockImprovements.slice(0, 8)) {
        lweOutput.textContent += `\n  [${imp.blockStart}..${imp.blockEnd}] ||b0|| ${imp.headNormBefore.toFixed(3)} -> ${imp.insertedNorm.toFixed(3)}`;
      }
      if (reduction.blockImprovements.length > 8) {
        lweOutput.textContent += `\n  ... ${reduction.blockImprovements.length - 8} more`;
      }
    }
    if (result.shortVec) {
      lweOutput.textContent += `\nShortest basis vector found: [${result.shortVec.join(', ')}]`;
      lweOutput.textContent += `\nNorm: ${shortNorm!.toFixed(4)}`;
      lweOutput.textContent += `\nExpected-distribution target-norm reference: ${targetNorm.toFixed(4)} (gap ${(shortNorm! / targetNorm).toFixed(2)}x)`;
      // Reveal the primal-embedding structure of the recovered vector so the
      // lesson is visible, not asserted: the LWE vector is (-s, e, +-1). When
      // reduction surfaces that vector, its three blocks line up with the
      // secret, the error, and the embedding coordinate.
      const v = result.shortVec;
      const m = lweInstance.A.length;
      const embed = v[v.length - 1];
      if (Math.abs(embed) === 1 && v.length === n + m + 1) {
        const sign = -embed;
        const sBlock = v.slice(0, n).map((x) => sign * x);
        const eBlock = v.slice(n, n + m).map((x) => sign * x);
        lweOutput.textContent += '\nStructure (-s, e, +-1) read off this vector:';
        lweOutput.textContent += `\n  secret block -> s = [${sBlock.join(', ')}]`;
        lweOutput.textContent += `\n  error  block -> e = [${eBlock.join(', ')}]`;
        lweOutput.textContent += `\n  embed coord  -> ${embed} (anchors the shift)`;
      }
    }
    // Keep the lattice attack and the teaching baseline strictly separated, so a
    // baseline recovery is never mistaken for a lattice break.
    //
    // The success verdict must be the byte comparison against the real secret,
    // not the residual check. `ok` comes from a sigma-scaled residual, so above
    // roughly sigma = 5 an arbitrary short vector passes it — and the page used
    // to print SUCCESS over a recovered vector unrelated to the secret while
    // the line below quietly called it "close". A break the learner cannot
    // distinguish from a miss is not a break.
    const exact =
      !!result.recovered && result.recovered.join(',') === lweInstance.secret.join(',');
    const latticeOk = result.latticeSuccess && exact;
    lweOutput.textContent += `\n\nLattice attack result: ${latticeOk ? 'SUCCESS - secret read off a reduced short vector' : 'FAILED - reduction did not expose the (-s, e, +-1) vector'}`;
    if (ok && result.recoverMethod === 'short-vector' && !exact) {
      lweOutput.textContent +=
        '\n  -> the reduction returned a short vector, but it is NOT the (-s, e, +-1) target:' +
        '\n     the residual check it passed is sigma-scaled, so at this noise level short' +
        '\n     vectors exist that have nothing to do with the secret.';
    }
    if (result.recoverMethod === 'bruteforce' && result.recovered) {
      lweOutput.textContent += exact
        ? '\nTeaching baseline: brute force found the secret (exhaustive search over the tiny toy secret space)'
        : '\nTeaching baseline: brute force found a vector that passes the noise check, but it is not the secret';
      lweOutput.textContent += '\n  -> do NOT count baseline recovery as a lattice break';
    } else if (!latticeOk) {
      lweOutput.textContent +=
        n > 8
          ? '\nTeaching baseline: skipped (n too large for brute force)'
          : result.recoverMethod === 'short-vector'
            ? '\nTeaching baseline: not run (the wrong short vector above had already passed the noise check)'
            : '\nTeaching baseline: brute force did not recover the secret either';
    }
    if (ok) {
      const recovered = result.recovered!;
      lweOutput.textContent += `\nRecovered secret: [${recovered.join(', ')}] ${exact ? 'EXACT MATCH' : 'NOT the secret'}`;
      if (!exact) {
        lweOutput.textContent += `\n  actual secret:   [${lweInstance.secret.join(', ')}]`;
      }
    }
    // BKZ starts from an LLL-reduced basis, so a success only counts for BKZ when
    // plain LLL alone does not already hold the secret. Run LLL once to find out.
    let lllAlready = false;
    if (beta > 2 && latticeOk) {
      const lllOnly = recoverFromReducedBasis(
        lllReduce(lattice).reducedBasis, lweInstance.A, lweInstance.b, q, n, sigma,
      );
      lllAlready =
        lllOnly.latticeSuccess && lllOnly.recovered?.join(',') === lweInstance.secret.join(',');
    }
    lweOutput.textContent += `\n${
      beta === 2
        ? 'Why this run mattered: beta=2 uses plain LLL; no toy BKZ block tour was run.'
        : summarizeBKZImpact(reduction.tours, reduction.improvements, latticeOk, lllAlready, result.recoverMethod)
    }`;
    // The meter reports the NORM GAP, which is a real measurement — but its
    // label must not promise a break the byte comparison did not confirm. A
    // gap at or under 1 scores 100 because the vector is as short as the
    // target, and that is exactly the regime where a short vector unrelated to
    // the secret can appear, so "close to target regime" was being shown at
    // full confidence while recovery had failed.
    if (latticeOk) {
      updateLWEMeter(gapScore, 'short vector is the target: secret recovered exactly.', 'good');
    } else if (ok && result.recoverMethod === 'short-vector') {
      updateLWEMeter(
        gapScore,
        'norm gap is small, but the vector found is not the secret.',
        'warn',
      );
    } else if (ok) {
      updateLWEMeter(gapScore, 'the recovered vector came from exhaustive search, not from the lattice.', 'warn');
    } else {
      updateLWEMeter(gapScore, 'short vector remains far from target regime.', 'bad');
    }
    lweProgress.value = 100;
  } catch (err) {
    const message = err instanceof Error ? err.message : 'Unknown attack error';
    lweOutput.textContent += `\nAttack error: ${message}`;
    updateLWEMeter(0, 'attack run errored before convergence.', 'bad');
    lweProgress.value = 0;
  }
});

byId<HTMLButtonElement>('kyber-try').addEventListener('click', () => {
  // ML-KEM-512 (FIPS 203) is k = 2 polynomials of degree 256 over Z_q, so its LWE
  // dimension is k*256 = 512 -- not 256. The primal embedding lattice built from a
  // matching number of samples is therefore roughly 2*512 + 1 = 1025-dimensional,
  // not 513. An earlier version of this panel printed n=256 and dimension~513,
  // which conflated the polynomial degree with the LWE dimension.
  const degree = 256;
  const k = 2;
  const lweDim = k * degree; // 512
  const q = 3329;
  const embedDim = 2 * lweDim + 1; // ~1025
  const reqBeta = 406;
  const classicalCoreSvpBits = 118;
  lweOutput.textContent += `\n\nKyber-like test (illustrative figures -- nothing below is computed here):`;
  lweOutput.textContent += `\nML-KEM-512: k=${k} polynomials of degree ${degree}, so LWE dimension = k*${degree} = ${lweDim}.`;
  lweOutput.textContent += `\nq=${q}, error = centered binomial (eta1=3, eta2=2), primal embedding dimension ~${embedDim}.`;
  lweOutput.textContent += '\nBKZ-2 (LLL) does not recover target-length vectors in this regime.';
  lweOutput.textContent += `\nHistorical Kyber v3.02 Table 4: beta=${reqBeta}, classical core-SVP hardness=${classicalCoreSvpBits} bits.`;
  lweOutput.textContent += '\nThose figures belong to the August 2021 Kyber v3.02 analysis, not to FIPS 203';
  lweOutput.textContent += '\nand not to Exhibit 5\'s teaching';
  lweOutput.textContent += '\nformula: that formula returns beta~11 at n=256, roughly 37x too small. See the';
  lweOutput.textContent += '\n"Rough teaching model" note under Exhibit 5 -- the formula gives a shape, this a number.';
  lweOutput.textContent += '\nThis is why real Kyber parameters resist LLL/BKZ at practical resources.';
  updateLWEMeter(1, 'Kyber-scale regime: norm gap is overwhelmingly large.', 'bad');
});

const exploreN = byId<HTMLInputElement>('explore-n');
const exploreLeft = byId<HTMLPreElement>('explore-left');
const exploreRight = byId<HTMLPreElement>('explore-right');
const thresholdCanvas = byId<HTMLCanvasElement>('threshold-chart');

function drawThresholdChart(nNow: number): void {
  const ctx = thresholdCanvas.getContext('2d');
  if (!ctx) return;
  ctx.clearRect(0, 0, thresholdCanvas.width, thresholdCanvas.height);
  ctx.strokeStyle = '#345';
  ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i += 1) {
    const y = 20 + i * 55;
    ctx.beginPath();
    ctx.moveTo(40, y);
    ctx.lineTo(thresholdCanvas.width - 20, y);
    ctx.stroke();
  }

  ctx.strokeStyle = '#00ff88';
  ctx.lineWidth = 2;
  ctx.beginPath();
  for (let n = 4; n <= 256; n += 1) {
    const beta = n / (2 * Math.log2(3329 / 1));
    const cost = 0.292 * beta;
    const x = 40 + ((n - 4) / (256 - 4)) * (thresholdCanvas.width - 60);
    const y = thresholdCanvas.height - 20 - clamp(cost / 140, 0, 1) * (thresholdCanvas.height - 40);
    if (n === 4) ctx.moveTo(x, y);
    else ctx.lineTo(x, y);
  }
  ctx.stroke();

  const xNow = 40 + ((nNow - 4) / (256 - 4)) * (thresholdCanvas.width - 60);
  ctx.strokeStyle = '#ffd700';
  ctx.beginPath();
  ctx.moveTo(xNow, 20);
  ctx.lineTo(xNow, thresholdCanvas.height - 20);
  ctx.stroke();

  const xThreshold = 40 + ((50 - 4) / (256 - 4)) * (thresholdCanvas.width - 60);
  ctx.strokeStyle = '#ffaa00';
  ctx.beginPath();
  ctx.moveTo(xThreshold, 20);
  ctx.lineTo(xThreshold, thresholdCanvas.height - 20);
  ctx.stroke();
  ctx.fillStyle = '#ccc';
  ctx.font = '12px "JetBrains Mono", monospace';
  ctx.fillText('n~50 (rough teaching heuristic, not a security boundary)', xThreshold + 8, 34);
}

function renderEx5(): void {
  const n = Number(exploreN.value);
  const q = 3329;
  const sigma = 1;
  const approxFactorExp = n / 2;
  const beta = n / (2 * Math.log2(q / sigma));
  const costExp = 0.292 * beta;
  const insecure = n <= 20;
  exploreLeft.textContent = [
    'INSECURE (toy-ish)',
    `n=${Math.min(n, 16)}, q=101, sigma=3`,
    `SVP approx factor 2^(n/2)=2^${(Math.min(n, 16) / 2).toFixed(1)}`,
    `Required beta~${(Math.min(n, 16) / (2 * Math.log2(101 / 3))).toFixed(1)}`,
    'Status: BROKEN by LLL/BKZ-2 for tiny dimensions',
  ].join('\n');
  // The right column is the SAME toy heuristic evaluated at Kyber-like q, not a
  // security estimate for Kyber. At n=256 it returns beta~11 / cost~2^3, while
  // Kyber v3.02 Table 4's historical core-SVP figures are beta=406 and 118
  // classical bits. Both numbers are shown so the gap is visible rather than
  // implied, and are not presented as a current FIPS 203 estimate.
  const kyberBeta = 406;
  const kyberClassicalBits = 118;
  const heuristicAt256 = 256 / (2 * Math.log2(q / sigma));
  exploreRight.textContent = [
    'SAME HEURISTIC, at Kyber-like q',
    `n=${n}, q=${q}, sigma=${sigma}`,
    `SVP approx factor: 2^${approxFactorExp.toFixed(1)}`,
    `Heuristic beta~${beta.toFixed(2)}`,
    `Heuristic cost~2^${costExp.toFixed(2)}`,
    '',
    'For contrast: ML-KEM-512 parameters plus historical Kyber v3.02 figures:',
    `  LWE dimension 512 (k=2 x degree 256); v3.02: beta=${kyberBeta}, ${kyberClassicalBits} classical bits`,
    `  this heuristic at n=256 gives beta~${heuristicAt256.toFixed(1)}`,
    `  -> off by a factor of ~${(kyberBeta / heuristicAt256).toFixed(0)} on beta. Do not extrapolate it.`,
    insecure ? 'Status: still toy scale' : 'Status: real parameters are out of reach -- but that',
    insecure ? '' : '        verdict comes from the published estimate, not the line above.',
  ].join('\n');
  exploreN.style.accentColor = n < 50 ? '#ff3366' : n < 100 ? '#ffaa00' : '#00ff88';
  drawThresholdChart(n);
  updateSliderAria(exploreN, 'parameter n');
}

exploreN.addEventListener('input', renderEx5);
bindRangeAria(lweN, 'n');
bindRangeAria(lweQ, 'q');
bindRangeAria(lweSigma, 'sigma');
bindRangeAria(lweBeta, 'beta');
bindRangeAria(exploreN, 'parameter n');

// ---- Exhibit 6: Merkle-Hellman trapdoor knapsack, and the LLL attack on it ----
//
// The trapdoor route and the attack route share NOTHING but the public weights
// and the ciphertext. `attackPublicOnly` is given a frozen object holding
// exactly { publicWeights, target, delta } and cannot reach the modulus, the
// multiplier, the private sequence or the plaintext. The "did it actually get
// the message?" comparison happens HERE, in the controller, after the attack
// has returned -- never inside it.
const mhN = byId<HTMLSelectElement>('mh-n');
const mhScale = byId<HTMLInputElement>('mh-scale');
const mhBits = byId<HTMLInputElement>('mh-bits');
const mhGenerate = byId<HTMLButtonElement>('mh-generate');
const mhDecrypt = byId<HTMLButtonElement>('mh-decrypt');
const mhAttack = byId<HTMLButtonElement>('mh-attack');
const mhStatus = byId<HTMLParagraphElement>('mh-status');
const mhKeys = byId<HTMLPreElement>('mh-keys');
const mhBasis = byId<HTMLPreElement>('mh-basis');
const mhOutput = byId<HTMLPreElement>('mh-output');

// Declared once and printed, rather than read off another exhibit's slider:
// Lenstra-Lenstra-Lovasz (1.5) permits any fixed 1/4 < delta < 1.
const MH_DELTA = 0.99;

const MH_DEFAULT_BITS: Record<string, string> = {
  '8': '01101001',
  '10': '0110100101',
  '12': '011010010110',
  '16': '0110100101100101',
};

interface MHInstance {
  keyPair: MerkleHellmanKeyPair;
  bits: number[];
  target: bigint;
  density: number;
  budget: ArithmeticBudget;
  n: number;
  scaleBits: number;
}

let mhInstance: MHInstance | null = null;

/**
 * Retire every displayed result.
 *
 * Any change to n, the scale, or the message bits invalidates the key, the
 * ciphertext, the lattice and the verdict all at once. Leaving a stale verdict
 * on screen beside changed inputs is how a reader ends up believing a number
 * that was computed from something else.
 */
function mhRetire(reason: string): void {
  mhInstance = null;
  mhKeys.textContent = '';
  mhBasis.textContent = '';
  mhOutput.textContent = '';
  mhDecrypt.disabled = true;
  mhAttack.disabled = true;
  mhStatus.textContent = reason;
  shExhibit6Changed();
}

function mhReadBits(n: number): number[] | null {
  const raw = mhBits.value.trim();
  if (!/^[01]+$/.test(raw)) return null;
  if (raw.length !== n) return null;
  const bits = raw.split('').map((c) => (c === '1' ? 1 : 0));
  return bits.some((b) => b === 1) ? bits : null;
}

function mhFormatWeights(label: string, weights: readonly bigint[]): string {
  return `${label}\n  [${weights.map((w) => w.toString()).join(', ')}]`;
}

mhN.addEventListener('change', () => {
  const next = MH_DEFAULT_BITS[mhN.value];
  if (next) mhBits.value = next;
  mhRetire(`n changed to ${mhN.value}. Previous key, ciphertext and verdict retired. Press Generate.`);
});
mhScale.addEventListener('input', () => {
  updateSliderAria(mhScale, 'private weight scale k in bits');
  mhRetire(`Scale changed to k=${mhScale.value} bits. Previous key, ciphertext and verdict retired. Press Generate.`);
});
mhBits.addEventListener('input', () => {
  mhRetire('Message changed. Previous key, ciphertext and verdict retired. Press Generate.');
});

mhGenerate.addEventListener('click', () => {
  const n = Number(mhN.value);
  const scaleBits = Number(mhScale.value);
  const bits = mhReadBits(n);
  if (!bits) {
    mhRetire(
      `Input error: the message must be exactly ${n} characters of 0 and 1, and not all zero. ` +
        `Got "${mhBits.value}".`,
    );
    return;
  }

  // A seed names an instance, not merely the beginning of one long mutable
  // stream. Rewind before every generation so the advertised invariant really
  // is "same seed + same parameters = same key and ciphertext."
  const activeSeed = getSeed();
  if (activeSeed !== null) setSeed(activeSeed);
  const keyPair = generateKeyPair(n, scaleBits);
  const target = encryptBits(keyPair.publicWeights, bits);
  const d = density(keyPair.publicWeights);
  const budget = arithmeticBudget(keyPair.publicWeights, target);
  const publicWeightSum = sumOf(keyPair.publicWeights as bigint[]);
  const inAlgorithmSvDomain = target >= 1n && target < publicWeightSum;
  mhInstance = { keyPair, bits, target, density: d, budget, n, scaleBits };

  const priv = keyPair.privateKey;
  const privSum = sumOf(priv.privateWeights as bigint[]);
  mhKeys.textContent = [
    'PRIVATE (the trapdoor -- visible only because this is a lesson)',
    mhFormatWeights("  a' superincreasing, Merkle-Hellman (1)", priv.privateWeights),
    `  sum(a') = ${privSum}`,
    `  m  = ${priv.modulus}   (m > sum(a'): ${priv.modulus > privSum}, Merkle-Hellman (8))`,
    `  w  = ${priv.multiplier}   w^-1 mod m = ${priv.multiplierInverse}`,
    '',
    'PUBLIC (everything an attacker is given)',
    mhFormatWeights('  a_i = w * a\'_i mod m, Merkle-Hellman (3)', keyPair.publicWeights),
    `  ciphertext S = sum(x_i * a_i) = ${target}`,
    '',
    `Density d = n / log2(max a_i) = ${n} / log2(${keyPair.publicWeights.reduce((a, b) => (a > b ? a : b)).toString()}) = ${d.toFixed(4)}`,
    'Input-basis arithmetic screen covers both Algorithm SV passes:',
    '  E = max(max a_i, M, sum(a_i)-M)',
    `  (n+1)*E^2 = ${budget.required.toExponential(3)} vs MAX_SAFE_INTEGER ${budget.limit}`,
    `  within budget: ${budget.withinBudget} (headroom x${budget.headroom.toFixed(1)})`,
  ].join('\n');

  if (budget.withinBudget && inAlgorithmSvDomain) {
    const basis = lagariasOdlyzkoBasis(keyPair.publicWeights, target);
    const embedded = plaintextVectorInLattice(keyPair.publicWeights, target, bits);
    mhBasis.textContent = [
      'Lagarias-Odlyzko Algorithm SV basis (2.4), as printed:',
      '  b_i     = (0,..,1,..,0, -a_i)',
      '  b_{n+1} = (0,..,0,      M)',
      'No scaling constant N, no centring at 1/2 -- this is NOT the Coster et al. embedding.',
      '',
      `The ${n + 1} x ${n + 1} pass-1 basis eligible to be handed to LLL (delta = ${MH_DELTA}):`,
      fmtMatrix(basis, n + 1),
      '',
      'Lagarias-Odlyzko (3.4): the plaintext vector is in this lattice.',
      `  sum(e_i * b_i) + b_{n+1} = [${embedded.join(', ')}]`,
      `  last coordinate = M - sum(e_i a_i) = ${embedded[n]}  (must be 0)`,
    ].join('\n');
  } else if (!inAlgorithmSvDomain) {
    mhBasis.textContent = [
      'Algorithm SV basis not handed to LLL.',
      `The published target domain is 1 <= M < sum(a_i); here M = ${target} and sum(a_i) = ${publicWeightSum}.`,
      'The trapdoor route remains exact BigInt arithmetic; press Run LLL Attack to see the named refusal.',
    ].join('\n');
  } else {
    mhBasis.textContent = [
      'Algorithm SV basis not materialized in Number and not handed to LLL.',
      'At least one of its two input bases is outside the declared exact-input screen.',
      'The trapdoor route remains exact BigInt arithmetic; press Run LLL Attack to see the named refusal.',
    ].join('\n');
  }

  mhOutput.textContent = [
    `Encrypted ${n} message bits b1..bn = ${bits.join('')} (b_i multiplies a_i; ascending weight index).`,
    `Ciphertext S = ${target}`,
    '',
    'Now: decrypt it with the trapdoor, then attack it without one.',
  ].join('\n');

  mhDecrypt.disabled = false;
  mhAttack.disabled = false;
  shExhibit6Changed();
  mhStatus.textContent =
    `Key generated: n=${n}, k=${scaleBits} bits, density ${d.toFixed(4)}` +
    (activeSeed === null ? ' (crypto-random).' : ` (seeded ${activeSeed}).`) +
    (!inAlgorithmSvDomain
      ? " The LLL route is outside Algorithm SV's published target domain."
      : budget.withinBudget
        ? ''
        : ' The LLL route is outside its input-basis arithmetic screen.');
});

mhDecrypt.addEventListener('click', () => {
  if (!mhInstance) return;
  const { keyPair, target, bits } = mhInstance;
  const result = decryptWithTrapdoor(keyPair.privateKey, target);
  const exact = result.bits.join('') === bits.join('');
  // Independent of the greedy pass and of the trapdoor: re-encrypt what came
  // back under the PUBLIC weights and check it reproduces the ciphertext. The
  // greedy loop agreeing with itself is not evidence; this is.
  const reEncrypted = encryptBits(keyPair.publicWeights, result.bits);
  mhOutput.textContent = [
    'TRAPDOOR ROUTE -- the legitimate receiver, holding w, m and a\'.',
    `  S  = ${target}`,
    `  S' = w^-1 * S mod m = ${result.transformedSum}        Merkle-Hellman (4)`,
    "  greedy pass over the superincreasing a', largest first, Merkle-Hellman (2):",
    `     recovered bits = ${result.bits.join('')}`,
    `     remainder after the pass = ${result.remainder} (must be 0: ${result.consistent})`,
    '',
    '  Independent check, using the PUBLIC weights only:',
    `     re-encrypting the recovered bits gives ${reEncrypted}`,
    `     equals the ciphertext S: ${reEncrypted === target}`,
    '',
    exact
      ? '  Trapdoor decryption: EXACT MATCH with the message that was sent.'
      : '  Trapdoor decryption: DOES NOT match the message that was sent.',
    '',
    'That route used the private key. The next one does not.',
  ].join('\n');
  mhStatus.textContent = exact
    ? 'Trapdoor decryption reproduced the message exactly.'
    : 'Trapdoor decryption did not reproduce the message.';
});

mhAttack.addEventListener('click', () => {
  if (!mhInstance) return;
  const { keyPair, target, bits, density: d, budget, n } = mhInstance;

  // Everything the attacker gets. Nothing private is in this object, and the
  // freeze is what makes that readable at the call site rather than a promise.
  const publicInstance: PublicKnapsackInstance = Object.freeze({
    publicWeights: keyPair.publicWeights,
    target,
    delta: MH_DELTA,
  });
  const result = attackPublicOnly(publicInstance);

  // Ground truth, computed HERE and only here, after the attack returned.
  const truth = enumerateSolutions(keyPair.publicWeights, target);
  const ambiguous = truth.count > 1;

  const lines: string[] = [
    'PUBLIC LATTICE ROUTE -- the attacker, holding only the public weights and S.',
    `  given: ${n} public weights, S = ${target}, delta = ${MH_DELTA}`,
    '  withheld: the private sequence, the modulus, the multiplier, its inverse, the plaintext',
    `  density d = ${d.toFixed(4)}, exact-arithmetic budget headroom x${budget.headroom.toFixed(1)}`,
    '',
  ];

  if (result.outcome === 'refused') {
    lines.push(`  REFUSED: ${result.refusal}`);
    mhOutput.textContent = lines.join('\n');
    mhStatus.textContent = `Attack refused: ${result.refusal}`;
    return;
  }

  lines.push(
    `  Exact lattice postcheck: reducedBasis = U * inputBasis and det(U) = +/-1 -> ${result.exactLatticeTransformVerified}`,
    '  (Gram-Schmidt decisions remain floating point; this exact BigInt postcheck proves lattice membership.)',
    '',
    `  Pass 1 (target as given): LLL returned a reduced basis after ${result.swapCount} swaps.`,
    `     its first reduced row: [${(result.reducedBasis[0] ?? []).join(', ')}]`,
    '     (the basis panel above and this row are pass 1; pass 2 reduces a second,',
    '      different basis built on sum(a_i) - M, which is not displayed)',
    '',
    `  Bounded candidate search, fully disclosed: ${result.rowsInspected} reduced rows inspected`,
    `  (at most 2*(n+1) = ${2 * (n + 1)}; Algorithm SV runs two passes, the second on sum(a_i) - M).`,
    `  Rows rejected: ${result.rejections.length}. There is no brute-force fallback.`,
  );
  for (const r of result.rejections.slice(0, 4)) {
    lines.push(`     pass ${r.pass} row ${r.row + 1}: rejected -- ${r.detail}`);
  }
  lines.push('');

  if (result.outcome === 'recovered' && result.bits) {
    const exact = result.bits.join('') === bits.join('');
    lines.push(
      `  Candidate read off pass ${result.pass}, reduced row ${(result.row ?? 0) + 1}, with lambda = ${result.lambda}:`,
      `     row  = [${(result.winningRow ?? []).join(', ')}]`,
      `     bits = ${result.bits.join('')}`,
      `  Verified in exact integer arithmetic: sum(bits_i * a_i) == S  ->  ${verifyCandidate(
        keyPair.publicWeights,
        target,
        result.bits,
      )}`,
      '',
      exact
        ? 'Lattice attack result: SUCCESS -- the sent message bits were recovered from public data alone.'
        : 'Lattice attack result: VERIFIED ALTERNATIVE -- a valid preimage was found, but not the sent message.',
      exact
        ? '  Ground truth (checked after the attack returned): EXACT MATCH with the sent message.'
        : '  Ground truth (checked after the attack returned): verifies, but is NOT the sent message.',
    );
  } else {
    lines.push(
      'Lattice attack result: FAILED -- no inspected row produced a verified candidate.',
      '  This is NOT a security result. It is one browser-scale LLL run on one toy instance.',
      '  A stronger reduction, a better embedding, or simply a different instance may succeed.',
    );
  }

  lines.push(
    '',
    `  Exhaustive ground truth (verifier side only, affordable because n = ${n} is toy):`,
    `     bit vectors whose public sum equals S: ${truth.count}`,
    ambiguous
      ? '     The instance is AMBIGUOUS: more than one message produces this ciphertext,'
      : '     The instance is unambiguous: exactly one message produces this ciphertext.',
    ambiguous
      ? '     so "recovering the message" is not well defined for it.'
      : '',
    '  That enumeration is ground truth, not an attack. Counting it as a break would be the',
    '  brute-force-disguised-as-an-attack mistake Exhibit 4 already guards against.',
    '',
    "What was NOT recovered: the original w, m and superincreasing a', or any equivalent decryption pair.",
    "Shamir's different attack seeks usable decryption information from the public key; Exhibit 7 runs it.",
  );

  mhOutput.textContent = lines.join('\n');
  mhStatus.textContent =
    result.outcome === 'recovered'
      ? result.bits?.join('') === bits.join('')
        ? 'Lattice attack recovered the sent message bits from public data alone.'
        : 'Lattice attack found a verified alternative preimage, not the sent message.'
      : 'Lattice attack found no verified candidate. That is not evidence of security.';
});

updateSliderAria(mhScale, 'private weight scale k in bits');

// ---- Exhibit 7: Shamir's attack on the PUBLIC KEY of Exhibit 6's scheme ----
//
// `shamirAttack` is handed a frozen object holding exactly { publicWeights }: no ciphertext,
// no modulus, no multiplier, no private sequence. Everything it is compared against -- the
// designer's pair, the sent message, Lagarias-Odlyzko on the same ciphertext -- is computed
// HERE, after it returns.
const shUseEx6 = byId<HTMLButtonElement>('sh-use-ex6');
const shUsePaper = byId<HTMLButtonElement>('sh-use-paper');
const shCurves = byId<HTMLSelectElement>('sh-curves');
const shAbort = byId<HTMLSelectElement>('sh-abort');
const shRun = byId<HTMLButtonElement>('sh-run');
const shStatus = byId<HTMLParagraphElement>('sh-status');
const shVerdict = byId<HTMLDivElement>('sh-verdict');
const shHeadline = byId<HTMLParagraphElement>('sh-headline');
const shChecks = byId<HTMLUListElement>('sh-checks');
const shNegative = byId<HTMLParagraphElement>('sh-negative');
const shOutput = byId<HTMLPreElement>('sh-output');
const shCShamir = byId<HTMLTableCellElement>('sh-c-shamir');
const shCLo = byId<HTMLTableCellElement>('sh-c-lo');
const shRawJson = byId<HTMLPreElement>('sh-raw-json');

interface ShKey {
  readonly source: 'exhibit-6' | 'paper';
  readonly label: string;
  readonly publicWeights: readonly bigint[];
  /** The designer's trapdoor pair in Shamir's notation: W_0 = U_0^-1 mod M_0, M_0. */
  readonly designer: { readonly multiplier: bigint; readonly modulus: bigint };
  readonly ciphertext: bigint;
  readonly sentBits: readonly number[];
}

/** Merkle and Hellman 1978, p. 526, as printed. */
const SH_PAPER_KEY: ShKey = {
  source: 'paper',
  label: 'the 1978 paper\'s n=5 example',
  publicWeights: [5457n, 1663n, 216n, 6013n, 7439n],
  designer: { multiplier: 3950n, modulus: 8443n },
  ciphertext: 15115n,
  sentBits: [0, 1, 0, 1, 1],
};

let shKey: ShKey | null = null;
/** The l and k the displayed verdict was computed with, or null when none is displayed. */
let shVerdictFor: { curves: string; abortAt: string } | null = null;

function shClearVerdict(): void {
  shVerdictFor = null;
  shVerdict.hidden = true;
  shHeadline.textContent = '';
  shChecks.replaceChildren();
  shChecks.hidden = true;
  shNegative.hidden = true;
  shNegative.textContent = '';
  shOutput.textContent = '';
  shRawJson.textContent = '';
  shCShamir.textContent = 'Not run yet';
  shCLo.textContent = 'Not run yet';
}

/** Exhibit 6 regenerated or retired its key: a verdict about the old key must go too. */
function shExhibit6Changed(): void {
  shUseEx6.disabled = mhInstance === null;
  if (shKey?.source !== 'exhibit-6') return;
  shKey = null;
  shClearVerdict();
  shRun.disabled = true;
  shStatus.textContent =
    "Exhibit 6's key changed. The Exhibit 7 key and verdict were retired. Press \"Use Exhibit 6's key\" again.";
}

function shLoad(key: ShKey, note: string): void {
  shKey = key;
  shClearVerdict();
  shRun.disabled = false;
  shStatus.textContent = `Loaded ${key.label}: n = ${key.publicWeights.length}, a_1 = ${key.publicWeights[0]}. ${note}`;
}

shUseEx6.addEventListener('click', () => {
  if (!mhInstance) return;
  const { keyPair, target, bits, n, scaleBits } = mhInstance;
  shLoad(
    {
      source: 'exhibit-6',
      label: `Exhibit 6's key (n=${n}, k=${scaleBits})`,
      publicWeights: keyPair.publicWeights,
      designer: { multiplier: keyPair.privateKey.multiplierInverse, modulus: keyPair.privateKey.modulus },
      ciphertext: target,
      sentBits: bits,
    },
    'Press Run.',
  );
});

shUsePaper.addEventListener('click', () => {
  shCurves.value = '4';
  shAbort.value = '1000';
  shLoad(
    SH_PAPER_KEY,
    'Set l = 4 and k = 1000: with only five weights every l leaves more than 100 accumulation points, and Shamir notes that changing k and l controls how often the algorithm gives up. Press Run.',
  );
});

function shControlsChanged(what: string): void {
  // Re-selecting the value the verdict was computed with is not a change.
  if (shVerdictFor === null) return;
  if (shVerdictFor.curves === shCurves.value && shVerdictFor.abortAt === shAbort.value) return;
  shClearVerdict();
  shStatus.textContent = `${what} Previous Shamir verdict retired. Press Run.`;
}
shCurves.addEventListener('change', () => shControlsChanged(`Curves changed to l = ${shCurves.value}.`));
shAbort.addEventListener('change', () => shControlsChanged(`Abort threshold changed to k = ${shAbort.value}.`));

function shCheckItem(name: string, ok: boolean, text: string): HTMLLIElement {
  const li = document.createElement('li');
  li.dataset.check = name;
  li.dataset.enforced = ok ? 'true' : 'false';
  li.textContent = `${ok ? 'PASS' : 'FAIL'} - ${text}`;
  return li;
}

const fraction = (f: { num: bigint; den: bigint }): string => `${f.num}/${f.den}`;

shRun.addEventListener('click', () => {
  if (!shKey) return;
  const key = shKey;
  const n = key.publicWeights.length;
  const curves = Number(shCurves.value);
  const abortAt = Number(shAbort.value);

  // Everything the attacker gets.
  const publicOnly: PublicKeyOnly = Object.freeze({ publicWeights: key.publicWeights });
  const result: ShamirResult = shamirAttack(publicOnly, { curves, abortAt });

  // Lagarias-Odlyzko on this key's one ciphertext, for the comparison row.
  const lo = attackPublicOnly(
    Object.freeze({ publicWeights: key.publicWeights, target: key.ciphertext, delta: MH_DELTA }),
  );
  const loText =
    lo.outcome === 'recovered'
      ? lo.bits?.join('') === key.sentBits.join('')
        ? 'Recovered the sent bits of this one ciphertext'
        : 'Found a different message with the same ciphertext'
      : lo.outcome === 'no-candidate'
        ? 'No verified candidate for this ciphertext'
        : `Refused: ${lo.refusal}`;

  const lines: string[] = [
    "SHAMIR'S ATTACK -- the attacker holds only the public weights. No ciphertext, no w, no m.",
    `  key: ${key.label}; n = ${n}; a_1 = ${key.publicWeights[0]}`,
    `  public weights: [${key.publicWeights.join(', ')}]`,
    `  density d = n / log2(max a_i) = ${density(key.publicWeights).toFixed(4)}`,
    '',
  ];

  shVerdictFor = { curves: shCurves.value, abortAt: shAbort.value };
  shVerdict.hidden = false;
  // An empty list is hidden: aborted and refused runs have no checks to show.
  shChecks.replaceChildren();
  shChecks.hidden = true;
  shNegative.hidden = true;
  shCLo.textContent = loText;

  const raw: Record<string, unknown> = {
    source: key.source,
    publicWeights: key.publicWeights.map(String),
    curves,
    abortAt,
    outcome: result.outcome,
    scanned: result.scanned,
    depthCounts: result.depthCounts,
    accumulationPointCount: result.accumulationPointCount,
    accumulationPoints: result.accumulationPoints.slice(0, 20).map((pt) => ({
      p: pt.p.toString(),
      offsets: pt.offsets.map(String),
    })),
    subintervalsExamined: result.subintervalsExamined,
    feasibleSubintervals: result.feasibleSubintervals,
    refusal: result.refusal,
    ciphertext: key.ciphertext.toString(),
    sentBits: key.sentBits.join(''),
    lagariasOdlyzko: { outcome: lo.outcome, bits: lo.bits?.join('') ?? null },
  };

  if (result.outcome === 'refused') {
    lines.push(`  REFUSED: ${result.refusal}`);
    shHeadline.textContent = 'REFUSED - no trapdoor was searched for.';
    shCShamir.textContent = 'Refused on this page (see the transcript)';
    shStatus.textContent = `Shamir's attack refused: ${result.refusal}`;
    shOutput.textContent = lines.join('\n');
    shRawJson.textContent = JSON.stringify(raw, null, 2);
    return;
  }

  lines.push(
    "PART 1 - accumulation points. Lenstra's integer programming is REPLACED here by a scan of every p in [0, a_1).",
    '  window for curve i:  -a_i / 2^(n-1)  <  p*a_i - q_i*a_1  <  a_1 / 2^(n-i)',
    `  values of p scanned: ${result.scanned}`,
    '  how many p survive the windows of curves 2..l:',
    ...result.depthCounts.map(
      (count, index) => `    l = ${index + 2}: ${count}${index + 2 === curves ? '   <- the l chosen for this run' : ''}`,
    ),
    `  with l = ${curves}: ${result.accumulationPointCount} accumulation points; the abort threshold is k = ${abortAt}.`,
    '  (p = 0 always passes, with every j = 0. The paper starts at p = 1; this scan keeps p = 0 so it covers every V.)',
  );

  if (result.outcome === 'aborted') {
    lines.push(
      '',
      `  ABORTED: ${result.accumulationPointCount} >= k = ${abortAt}. Part 2 is not run, and no trapdoor is reported.`,
      '  Shamir aborts here on purpose: too many points means too much Part 2 work, and he notes that',
      '  changing k and l controls the share of keys the algorithm fails on. Add a curve or raise k.',
      '  An abort is not a security result.',
    );
    shHeadline.textContent = `ABORTED - ${result.accumulationPointCount} accumulation points, at or over k = ${abortAt}. No trapdoor reported.`;
    shCShamir.textContent = `Aborted at ${result.accumulationPointCount} accumulation points (k = ${abortAt})`;
    shStatus.textContent = `Shamir's attack aborted: ${result.accumulationPointCount} accumulation points with l = ${curves}. Add a curve or raise k. That is not a security result.`;
    shOutput.textContent = lines.join('\n');
    shRawJson.textContent = JSON.stringify(raw, null, 2);
    return;
  }

  const shown = result.accumulationPoints.slice(0, 6);
  lines.push(
    '  first accumulation points (p, then j_i = p*a_i - q_i*a_1 for i = 2..l):',
    ...shown.map((pt) => `    p = ${pt.p}   j = [${pt.offsets.join(', ')}]`),
    result.accumulationPoints.length > shown.length
      ? `    ... and ${result.accumulationPoints.length - shown.length} more`
      : '',
    '',
    'PART 2 - inside each [p/a_1, (p+1)/a_1) every sawtooth is a line V*a_i - r_i between its breaks.',
    `  linear pieces examined: ${result.subintervalsExamined}`,
    `  pieces where "superincreasing, positive, total below 1" has a solution: ${result.feasibleSubintervals}`,
  );

  if (result.outcome === 'no-trapdoor' || result.trapdoor === null) {
    lines.push('', '  No piece admits a trapdoor pair, so no trapdoor is reported.');
    shHeadline.textContent = 'NO TRAPDOOR FOUND - no linear piece admits a trapdoor pair.';
    shCShamir.textContent = 'No trapdoor pair found';
    shStatus.textContent = "Shamir's attack found no trapdoor pair for this key.";
    shOutput.textContent = lines.join('\n');
    shRawJson.textContent = JSON.stringify(raw, null, 2);
    return;
  }

  const trap = result.trapdoor;
  // The checks below are recomputed here from the public weights and the pair, with the
  // Merkle-Hellman (1) checker of Exhibit 6 -- not read back from the search's own result.
  const transformed = key.publicWeights.map((a) => (trap.multiplier * a) % trap.modulus);
  const superincreasing = transformed.every((t) => t > 0n) && firstNonSuperincreasingIndex(transformed) === -1;
  const total = sumOf(transformed);
  const belowModulus = total < trap.modulus;
  const every = decryptEveryMessage(key.publicWeights, { ...trap, weights: transformed });
  const own = decryptWithTrapdoorPair({ ...trap, weights: transformed }, key.ciphertext);
  const ownOk = own.consistent && own.bits.join('') === key.sentBits.join('');
  const sameAsDesigner =
    trap.multiplier === key.designer.multiplier && trap.modulus === key.designer.modulus;
  const allPass = superincreasing && belowModulus && every.correct === every.tested && ownOk;

  lines.push(
    `  smallest W/M found: W* = ${trap.multiplier}, M* = ${trap.modulus}`,
    `  from the piece (${fraction(trap.interval.lo)}, ${fraction(trap.interval.hi)}) in the interval of p = ${trap.accumulationPoint}`,
    '',
    'RECOVERED TRAPDOOR PAIR',
    `  W* * a_i mod M* = [${transformed.join(', ')}]`,
    `  superincreasing: ${superincreasing};  sum = ${total} < M* = ${trap.modulus}: ${belowModulus}`,
    '',
    "DESIGNER'S PAIR (shown because this is a lesson; the attack never saw it)",
    `  W_0 = w^-1 mod m = ${key.designer.multiplier},  M_0 = m = ${key.designer.modulus}`,
    `  recovered pair equals the designer's: ${sameAsDesigner}`,
    '',
    'DECRYPTION WITH THE RECOVERED PAIR',
    `  this key's ciphertext c = ${key.ciphertext}:  W* * c mod M* = ${own.transformed}, greedy pass -> ${own.bits.join('')}`,
    `  sent bits: ${key.sentBits.join('')}  -> match: ${ownOk}`,
    `  every one of the 2^${n} = ${every.tested} messages, encrypted with the PUBLIC weights and decrypted with (W*, M*): ${every.correct} correct`,
  );

  shChecks.append(
    shCheckItem('superincreasing', superincreasing, `W*·a_i mod M* is superincreasing: [${transformed.join(', ')}]`),
    shCheckItem('below-modulus', belowModulus, `their sum ${total} is below M* = ${trap.modulus}`),
    shCheckItem(
      'every-message',
      every.correct === every.tested,
      `all ${every.tested} possible messages decrypt correctly (${every.correct} of ${every.tested})`,
    ),
    shCheckItem('own-ciphertext', ownOk, `this key's ciphertext ${key.ciphertext} decrypts to the sent bits ${key.sentBits.join('')}`),
  );
  shChecks.hidden = false;

  if (!allPass) {
    shHeadline.textContent = 'TRAPDOOR CHECK FAILED - the pair is not reported as a break.';
    shCShamir.textContent = 'The recovered pair failed a check';
    shStatus.textContent = "Shamir's attack returned a pair that failed a check; it is not reported as a break.";
  } else if (sameAsDesigner) {
    shHeadline.textContent = "DECRYPTS EVERY MESSAGE - and here it IS the designer's pair";
    shNegative.hidden = false;
    shNegative.textContent =
      `On this key the smallest trapdoor pair happens to be the designer's own (W_0, M_0) = (${key.designer.multiplier}, ${key.designer.modulus}). ` +
      'That is a property of this key, not of the attack: Shamir looks for the smallest pair, and it is usually a different one.';
    shCShamir.textContent = `Decrypted ${every.correct} of ${every.tested} messages with one recovered pair`;
    shStatus.textContent = `Trapdoor pair (${trap.multiplier}, ${trap.modulus}) decrypts all ${every.tested} messages. Here it is the designer's own pair.`;
  } else {
    shHeadline.textContent = "DECRYPTS EVERY MESSAGE - AND IS NOT THE DESIGNER'S KEY";
    shNegative.hidden = false;
    shNegative.textContent =
      `What keeping the designer's pair secret did not buy: (W_0, M_0) = (${key.designer.multiplier}, ${key.designer.modulus}) was never found ` +
      `and the attacker still does not know it, yet a different pair, (${trap.multiplier}, ${trap.modulus}), computed from the public key alone, ` +
      `reads all ${every.tested} messages. In the basic scheme the secrecy of the messages never rested on that particular pair.`;
    shCShamir.textContent = `Decrypted ${every.correct} of ${every.tested} messages with one recovered pair`;
    shStatus.textContent = `Trapdoor pair (${trap.multiplier}, ${trap.modulus}) decrypts all ${every.tested} messages, and it is not the designer's (${key.designer.multiplier}, ${key.designer.modulus}).`;
  }

  raw.trapdoor = {
    multiplier: trap.multiplier.toString(),
    modulus: trap.modulus.toString(),
    weights: transformed.map(String),
    accumulationPoint: trap.accumulationPoint.toString(),
    interval: { lo: fraction(trap.interval.lo), hi: fraction(trap.interval.hi) },
  };
  raw.designer = { multiplier: key.designer.multiplier.toString(), modulus: key.designer.modulus.toString() };
  raw.sameAsDesigner = sameAsDesigner;
  raw.everyMessage = { tested: every.tested, correct: every.correct };
  raw.decryptedBits = own.bits.join('');
  shOutput.textContent = lines.join('\n');
  shRawJson.textContent = JSON.stringify(raw, null, 2);
});

// ---- Reproducible labs: seeding, shareable links, canonical labs ----
const labSeed = byId<HTMLInputElement>('lab-seed');
const labPreset = byId<HTMLSelectElement>('lab-preset');
const labStatus = byId<HTMLParagraphElement>('lab-status');

function updateLabStatus(extra?: string): void {
  const seed = getSeed();
  const base =
    seed !== null
      ? `Mode: seeded (seed=${seed}) - reproducible: same seed + parameters give the same instance.`
      : 'Mode: crypto-random (not reproducible). Enter a seed for repeatable runs.';
  labStatus.textContent = extra ? `${base} ${extra}` : base;
}

function applySeedFromInput(): void {
  const raw = labSeed.value.trim();
  if (raw === '') {
    setSeed(null);
  } else {
    const parsed = Number(raw);
    setSeed(Number.isFinite(parsed) ? parsed : null);
    if (!Number.isFinite(parsed)) labSeed.value = '';
  }
  updateLabStatus();
}

function refreshLWEAria(): void {
  updateSliderAria(lweN, 'n');
  updateSliderAria(lweQ, 'q');
  updateSliderAria(lweSigma, 'sigma');
  updateSliderAria(lweBeta, 'beta');
}

function buildLabQuery(): string {
  const p = new URLSearchParams();
  const seed = getSeed();
  if (seed !== null) p.set('seed', String(seed));
  p.set('n', lweN.value);
  p.set('q', lweQ.value);
  p.set('sigma', lweSigma.value);
  p.set('beta', lweBeta.value);
  p.set('dim', lllDim.value);
  p.set('delta', lllDelta.value);
  p.set('matrix', lllMatrix.value);
  p.set('en', exploreN.value);
  p.set('mhn', mhN.value);
  p.set('mhk', mhScale.value);
  p.set('mhbits', mhBits.value);
  return p.toString();
}

function applyLabQuery(query: string): void {
  const p = new URLSearchParams(query);
  if (p.has('seed')) {
    const s = Number(p.get('seed'));
    if (Number.isFinite(s)) {
      labSeed.value = String(Math.trunc(s));
      setSeed(s);
    }
  }
  const setIf = (key: string, el: HTMLInputElement | HTMLSelectElement | HTMLTextAreaElement) => {
    const v = p.get(key);
    if (v !== null) el.value = v;
  };
  setIf('n', lweN);
  setIf('q', lweQ);
  setIf('sigma', lweSigma);
  setIf('beta', lweBeta);
  setIf('dim', lllDim);
  setIf('delta', lllDelta);
  setIf('matrix', lllMatrix);
  setIf('en', exploreN);
  setIf('mhn', mhN);
  setIf('mhk', mhScale);
  setIf('mhbits', mhBits);
  refreshLWEAria();
  updateSliderAria(lllDelta, 'delta');
  updateSliderAria(mhScale, 'private weight scale k in bits');
  resetLLL();
  renderEx5();
  updateLabStatus();
}

byId<HTMLButtonElement>('lab-apply-seed').addEventListener('click', applySeedFromInput);
labSeed.addEventListener('change', applySeedFromInput);

byId<HTMLButtonElement>('lab-copy-link').addEventListener('click', async () => {
  const url = `${location.origin}${location.pathname}#${buildLabQuery()}`;
  try {
    location.hash = buildLabQuery();
  } catch {
    /* ignore hash write failures */
  }
  try {
    await navigator.clipboard.writeText(url);
    updateLabStatus('Lab link copied to clipboard.');
  } catch {
    updateLabStatus(`Copy failed - link is in the address bar.`);
  }
});

interface CanonicalLab {
  seed: number;
  focus: string;
  note: string;
  apply: () => void;
}

const CANONICAL_LABS: Record<string, CanonicalLab> = {
  'swap-cascade': {
    seed: 7,
    focus: 'exhibit-3',
    note: 'Use Step to watch each swap; the lattice determinant never changes.',
    apply: () => {
      lllDim.value = '2';
      lllDelta.value = '0.99';
      lllMatrix.value = '233 144\n144 89';
      updateSliderAria(lllDelta, 'delta');
      resetLLL();
    },
  },
  'delta-sensitivity': {
    seed: 1,
    focus: 'exhibit-3',
    note: 'Run as-is (delta=0.5), then raise delta toward 0.99 and Reset to compare swap counts.',
    apply: () => {
      lllDim.value = '2';
      lllDelta.value = '0.5';
      lllMatrix.value = '40 1\n39 1';
      updateSliderAria(lllDelta, 'delta');
      resetLLL();
    },
  },
  'toy-lwe-success': {
    seed: 1234,
    focus: 'exhibit-4',
    note: 'Instance generated. Click "Run LLL/BKZ Attack" - the secret is read off the short vector.',
    apply: () => {
      lweN.value = '4';
      lweQ.value = '71';
      lweSigma.value = '2';
      lweBeta.value = '2';
      refreshLWEAria();
      byId<HTMLButtonElement>('lwe-generate').click();
    },
  },
  'bkz-helps': {
    seed: 5,
    focus: 'exhibit-4',
    note: 'Generated at beta=6. Run the attack, then set beta to 2 and run again on the same instance.',
    apply: () => {
      lweN.value = '8';
      lweQ.value = '53';
      lweSigma.value = '2';
      lweBeta.value = '6';
      refreshLWEAria();
      byId<HTMLButtonElement>('lwe-generate').click();
    },
  },
  'kyber-failure': {
    seed: 0,
    focus: 'exhibit-5',
    note: 'In the Parameter Explorer, drag n toward 256 - required beta and attack cost explode out of reach.',
    apply: () => {
      exploreN.value = '256';
      renderEx5();
    },
  },
};

labPreset.addEventListener('change', () => {
  const lab = CANONICAL_LABS[labPreset.value];
  if (!lab) return;
  labSeed.value = String(lab.seed);
  setSeed(lab.seed);
  lab.apply();
  updateLabStatus(lab.note);
  document.getElementById(lab.focus)?.scrollIntoView({ block: 'start' });
});

// Challenge "Set up" buttons reuse the canonical-lab machinery: select the lab
// and fire its change handler so each challenge loads a reproducible setup.
document.querySelectorAll<HTMLButtonElement>('.challenge-setup').forEach((btn) => {
  btn.addEventListener('click', () => {
    const lab = btn.dataset.lab;
    if (!lab || !(lab in CANONICAL_LABS)) return;
    labPreset.value = lab;
    labPreset.dispatchEvent(new Event('change'));
  });
});

renderEx1();
renderEx2();
updateSliderAria(lllDelta, 'delta');
resetLLL();
renderEx5();

// Apply a shared lab link if present, otherwise show the default status.
if (location.hash.length > 1) {
  applyLabQuery(location.hash.slice(1));
} else {
  updateLabStatus();
}

// ---- Student Challenge: the knapsack attack of Exhibit 6, written by the student in Python ----
const challenge = document.getElementById('challenge');
if (challenge) {
  mountLllBreakChallenge(challenge);

  // Earlier Challenge links in the Crypto Lab catalog used these two names.
  const openOldLinks = (): void => {
    if (location.hash !== '#student-adversary' && location.hash !== '#attack-challenge') return;
    history.replaceState(null, '', `${location.pathname}${location.search}#challenge`);
    challenge.scrollIntoView({ block: 'start' });
  };
  openOldLinks();
  window.addEventListener('hashchange', openOldLinks);
}
