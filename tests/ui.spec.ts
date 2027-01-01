import { test, expect } from '@playwright/test';
import AxeBuilder from '@axe-core/playwright';

test.beforeEach(async ({ page }) => {
  await page.goto('.');
  // Settle the `rise` fade-in before anything scans: axe otherwise samples the
  // exhibits mid-animation at partial opacity and reports phantom
  // color-contrast failures. (Same killMotion tactic as the e2e a11y gate;
  // the config-level reducedMotion option is not honored by this runner.)
  await page.addStyleTag({
    content: `*,*::before,*::after{animation:none!important;transition:none!important}`,
  });
  // The app renders into #app via main.ts; wait for the first exhibit.
  await expect(page.getByRole('heading', { name: /What Is a Lattice/i })).toBeVisible();
});

test('renders all exhibits and the labs/challenges sections', async ({ page }) => {
  for (const name of [
    /Reproducible Labs/i,
    /What Is a Lattice/i,
    /Gram-Schmidt/i,
    /LLL Step-by-Step/i,
    /Break a Toy LWE Instance/i,
    /Parameter Explorer/i,
    /Knapsack Trapdoors/i,
    /Challenges/i,
  ]) {
    await expect(page.getByRole('heading', { name })).toBeVisible();
  }
});

test('exactly one banner landmark and a working skip link', async ({ page }) => {
  // The shared site header is the only banner; the page title bar must not be one.
  await expect(page.getByRole('banner')).toHaveCount(1);
  const skip = page.getByRole('link', { name: /skip to main content/i });
  await expect(skip).toHaveCount(1);
  await expect(page.locator('#main-content')).toHaveCount(1);
});

test('basis changes retire the prior verdict and collinear vectors disable re-basing', async ({ page }) => {
  const button = page.locator('#same-lattice-btn');
  const status = page.locator('#same-lattice-label');
  await expect(button).toBeEnabled();
  await button.click();
  await expect(status).toHaveText('Same lattice. Same det. Uglier basis.');

  await page.locator('#b1-angle').fill('26');
  await expect(status).toHaveText('Basis changed. Previous same-lattice comparison retired.');
  await expect(status).not.toContainText('Same lattice. Same det.');

  await page.locator('#b1-angle').fill('0');
  await page.locator('#b2-angle').fill('0');
  await expect(page.locator('#det-label')).toHaveText('det(Lambda) = 0.000');
  await expect(button).toBeDisabled();
  await expect(status).toContainText('do not form a rank-2 lattice basis');
});

test('LLL step shows the unimodular-transform invariant', async ({ page }) => {
  await page.locator('#lll-matrix').fill('2 1\n1 2');
  await page.locator('#lll-reset').click();
  await page.getByRole('button', { name: 'Step', exact: true }).click();
  const metrics = page.locator('#lll-metrics');
  await expect(metrics).toContainText(/det\(U\)=-?1 \(unimodular\)/);
  await expect(metrics).toContainText('Lattice det |det B|: 3.000 -> 3.000 (floating-point display rounded to three decimals)');
});

test('toy LWE attack recovers by genuine reduction, not the baseline', async ({ page }) => {
  await page.locator('#lab-seed').fill('1234');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  await page.getByRole('button', { name: 'Generate LWE Instance' }).click();
  await expect(page.locator('#lwe-output')).toContainText(/Secret s =/);
  await page.getByRole('button', { name: 'Run LLL/BKZ Attack' }).click();
  const out = page.locator('#lwe-output');
  await expect(out).toContainText(/Lattice attack result: SUCCESS/);
  await expect(out).toContainText(/EXACT MATCH/);
  await expect(out).toContainText(/Running LLL \(beta=2 convention\)/);
  await expect(out).toContainText(/no toy BKZ block tour was run/i);
});

test('a BKZ run that improved nothing is not credited with the recovery', async ({ page }) => {
  // Seed 1234 on the page's own defaults: plain LLL already holds the target
  // vector, BKZ-4 improves no block, and the page used to say the basis "stayed
  // too coarse to expose a useful secret vector" under an exact recovery.
  await page.locator('#lab-seed').fill('1234');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  await page.locator('#lwe-beta').fill('4');
  await page.getByRole('button', { name: 'Generate LWE Instance' }).click();
  await page.getByRole('button', { name: 'Run LLL/BKZ Attack' }).click();
  const out = page.locator('#lwe-output');
  await expect(out).toContainText('improvements: 0');
  await expect(out).toContainText('Lattice attack result: SUCCESS');
  await expect(out).toContainText('EXACT MATCH');
  await expect(out).toContainText('does not show BKZ beating LLL');
  await expect(out).not.toContainText('too coarse');
});

test('the BKZ preset fails with plain LLL and succeeds with BKZ-6 on one instance', async ({ page }) => {
  await page.locator('#lab-preset').selectOption('bkz-helps');
  const out = page.locator('#lwe-output');
  await expect(out).toContainText('Embedding lattice (21x21)');
  // The transcript is appended to, so each run is read after its own heading.
  const lastRun = async () => ((await out.textContent()) ?? '').split('\n\nRunning ').pop() ?? '';

  await page.getByRole('button', { name: 'Run LLL/BKZ Attack' }).click();
  await expect(out).toContainText('toy unprojected BKZ-6', { timeout: 30_000 });
  const bkz = await lastRun();
  expect(bkz).toContain('improvements: 3');
  expect(bkz).toContain('Norm: 7.8740');
  expect(bkz).toContain('Lattice attack result: SUCCESS');
  expect(bkz).toContain('EXACT MATCH');
  expect(bkz).toContain('Plain LLL alone did not expose (-s, e, +-1) on this instance.');

  await page.locator('#lwe-beta').fill('2');
  await page.getByRole('button', { name: 'Run LLL/BKZ Attack' }).click();
  await expect(out).toContainText('LLL (beta=2 convention)', { timeout: 30_000 });
  const lll = await lastRun();
  expect(lll).toContain('Norm: 15.4');
  expect(lll).toContain('Lattice attack result: FAILED');
  expect(lll).not.toContain('Lattice attack result: SUCCESS');
});

test('moving sliders after Generate does not desync n/q/sigma (bug-1 guard)', async ({
  page,
}) => {
  await page.locator('#lwe-n').fill('4');
  await page.getByRole('button', { name: 'Generate LWE Instance' }).click();
  await expect(page.locator('#lwe-output')).toContainText(/Secret s =/);
  // Change n on the slider AFTER generating; the attack must use the instance's n.
  await page.locator('#lwe-n').fill('8');
  await page.getByRole('button', { name: 'Run LLL/BKZ Attack' }).click();
  const out = page.locator('#lwe-output');
  await expect(out).toContainText(/Lattice attack result:/);
  // The recovered secret must have length 4 (the generated n), not 8.
  const text = (await out.textContent()) ?? '';
  const match = text.match(/Recovered secret: \[([^\]]*)\]/);
  if (match) {
    const count = match[1].split(',').filter((s) => s.trim().length > 0).length;
    expect(count).toBe(4);
  }
});

test('Kyber-512 button never reports a lattice recovery', async ({ page }) => {
  await page.getByRole('button', { name: /Try Kyber-512 parameters/i }).click();
  const out = page.locator('#lwe-output');
  await expect(out).toContainText(/Kyber-like test/i);
  await expect(out).toContainText(/does not recover/i);
  await expect(out).not.toContainText(/Lattice attack result: SUCCESS/);
});

test('seeded generation is reproducible from the UI', async ({ page }) => {
  const readSecret = async () => {
    const t = (await page.locator('#lwe-output').textContent()) ?? '';
    return (t.match(/Secret s = \[([^\]]*)\]/) ?? [])[1] ?? '';
  };
  await page.locator('#lab-seed').fill('99');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  await page.getByRole('button', { name: 'Generate LWE Instance' }).click();
  const first = await readSecret();
  await page.getByRole('button', { name: 'Generate LWE Instance' }).click();
  const second = await readSecret();
  expect(first.length).toBeGreaterThan(0);
  expect(second).toBe(first);
});

test('canonical lab preset loads a reproducible setup', async ({ page }) => {
  await page.locator('#lab-preset').selectOption('toy-lwe-success');
  await expect(page.locator('#lwe-output')).toContainText(/Secret s =/);
  await expect(page.locator('#lab-status')).toContainText(/seeded/i);
});

test('no critical or serious accessibility violations', async ({ page }) => {
  const results = await new AxeBuilder({ page })
    .withTags(['wcag2a', 'wcag2aa'])
    .analyze();
  const blocking = results.violations.filter(
    (v) => v.impact === 'critical' || v.impact === 'serious',
  );
  expect(
    blocking,
    blocking.map((v) => `${v.id}: ${v.help}`).join('\n'),
  ).toEqual([]);
});

test('SUCCESS is never printed over a vector that is not the secret', async ({ page }) => {
  // The defect this pins: the verdict was `ok && recoverMethod === 'short-vector'`
  // and never consulted the byte comparison computed a few lines later. `ok` is a
  // sigma-scaled residual check, so at higher noise an arbitrary short vector
  // passes it and the page printed "SUCCESS - secret read off a reduced short
  // vector" above a recovered vector unrelated to the secret. Challenge 5 walks
  // learners straight into this regime and promises a FAILED verdict.
  const out = page.locator('#lwe-output');
  let wrongVectors = 0;

  for (const sigma of ['5', '7', '9', '10']) {
    await page.locator('#lab-seed').fill('1234');
    await page.getByRole('button', { name: 'Apply seed' }).click();
    await page.locator('#lwe-sigma').fill(sigma);
    await page.getByRole('button', { name: 'Generate LWE Instance' }).click();
    await expect(out).toContainText(/Secret s =/);
    await page.getByRole('button', { name: 'Run LLL\/BKZ Attack' }).click();
    await expect(out).toContainText(/Lattice attack result:/);

    const text = (await out.textContent()) ?? '';
    if (/Lattice attack result: SUCCESS/.test(text)) {
      // A SUCCESS headline must be backed by the exact-match line.
      expect(text, `sigma ${sigma}: SUCCESS without EXACT MATCH`).toContain('EXACT MATCH');
      expect(text, `sigma ${sigma}: SUCCESS alongside a non-secret vector`).not.toContain(
        'NOT the secret',
      );
    }
    if (/NOT the secret/.test(text)) {
      // ...and a non-secret vector must never carry a SUCCESS headline.
      expect(text, `sigma ${sigma}: non-secret vector reported as SUCCESS`).not.toContain(
        'Lattice attack result: SUCCESS',
      );
      // Exhaustive search only starts when no short vector passed the noise
      // check, so here it never ran and the page must not report its result.
      expect(text, `sigma ${sigma}: brute force reported although it never ran`).not.toContain(
        'brute force did not recover',
      );
      expect(text).toContain('Teaching baseline: not run');
      wrongVectors += 1;
    }
  }
  expect(wrongVectors, 'no sigma produced a wrong short vector').toBeGreaterThan(0);
});


/* ---------------------------------------------------------------------- */
/* Exhibit 6 - Merkle-Hellman trapdoor knapsacks (E-K-09)                   */
/* ---------------------------------------------------------------------- */

/** Seed, then generate the pinned n=8 / k=14 instance the assertions below use. */
async function knapsackSetup(page: import('@playwright/test').Page): Promise<void> {
  await page.locator('#lab-seed').fill('1234');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  await page.locator('#mh-n').selectOption('8');
  await page.locator('#mh-scale').fill('14');
  await page.locator('#mh-bits').fill('01101001');
  await page.getByRole('button', { name: 'Generate Knapsack Key' }).click();
  await expect(page.locator('#mh-keys')).toContainText('PUBLIC (everything an attacker is given)');
}

/** Pull the public weights and ciphertext straight out of what the page rendered. */
function readPublicInstance(text: string): { weights: bigint[]; target: bigint } {
  const weights = (
    text.match(/a_i = w \* a'_i mod m, Merkle-Hellman \(3\)\n\s*\[([^\]]*)\]/) ?? []
  )[1];
  const target = (text.match(/ciphertext S = sum\(x_i \* a_i\) = (\d+)/) ?? [])[1];
  return {
    weights: (weights ?? '').split(',').map((w) => BigInt(w.trim())),
    target: BigInt(target ?? '0'),
  };
}

test('the knapsack exhibit ships empty, with both downstream controls locked', async ({ page }) => {
  await expect(page.locator('#mh-keys')).toBeEmpty();
  await expect(page.locator('#mh-basis')).toBeEmpty();
  await expect(page.locator('#mh-output')).toBeEmpty();
  await expect(page.locator('#mh-decrypt')).toBeDisabled();
  await expect(page.locator('#mh-attack')).toBeDisabled();
});

test('the generated key satisfies the two Merkle-Hellman conditions on screen', async ({ page }) => {
  await knapsackSetup(page);
  const text = (await page.locator('#mh-keys').textContent()) ?? '';

  // (8) is displayed as a computed boolean, not asserted in prose.
  expect(text).toContain("(m > sum(a'): true, Merkle-Hellman (8))");

  // Recompute the density from the weights the page itself printed, rather
  // than trusting the number beside them.
  const { weights, target } = readPublicInstance(text);
  expect(weights).toHaveLength(8);
  const max = weights.reduce((a, b) => (a > b ? a : b));
  const recomputed = 8 / Math.log2(Number(max));
  const shown = Number((text.match(/= (\d\.\d{4})\n/) ?? [])[1] ?? NaN);
  expect(Math.abs(recomputed - shown)).toBeLessThan(5e-5);

  // The ciphertext must be the subset sum of the bits that were encrypted.
  const bits = '01101001'.split('').map(Number);
  let sum = 0n;
  for (let i = 0; i < 8; i += 1) if (bits[i] === 1) sum += weights[i];
  expect(sum).toBe(target);

  // And the embedding really contains the plaintext vector.
  await expect(page.locator('#mh-basis')).toContainText(
    'last coordinate = M - sum(e_i a_i) = 0  (must be 0)',
  );
});

test('seeded knapsack generation rewinds to the same instance', async ({ page }) => {
  await page.locator('#lab-seed').fill('1234');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  await page.locator('#mh-n').selectOption('8');
  await page.locator('#mh-scale').fill('14');
  await page.locator('#mh-bits').fill('01101001');

  await page.getByRole('button', { name: 'Generate Knapsack Key' }).click();
  const first = (await page.locator('#mh-keys').textContent()) ?? '';
  await page.getByRole('button', { name: 'Generate Knapsack Key' }).click();
  const second = (await page.locator('#mh-keys').textContent()) ?? '';

  expect(first).toContain('PUBLIC (everything an attacker is given)');
  expect(second).toBe(first);
  await expect(page.locator('#mh-status')).toContainText('(seeded 1234)');
});

test('a copied lab link preserves every knapsack control', async ({ page }) => {
  await page.locator('#lab-seed').fill('10');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  await page.locator('#mh-n').selectOption('16');
  await page.locator('#mh-scale').fill('1');
  await page.locator('#mh-bits').fill('0101010101010101');
  await page.getByRole('button', { name: 'Copy lab link' }).click();

  const sharedUrl = page.url();
  expect(sharedUrl).toContain('mhn=16');
  expect(sharedUrl).toContain('mhk=1');
  expect(sharedUrl).toContain('mhbits=0101010101010101');

  await page.goto(sharedUrl);
  await expect(page.locator('#mh-n')).toHaveValue('16');
  await expect(page.locator('#mh-scale')).toHaveValue('1');
  await expect(page.locator('#mh-bits')).toHaveValue('0101010101010101');
  await expect(page.locator('#lab-status')).toContainText('seed=10');
});

test('trapdoor decryption reproduces the message that was encrypted', async ({ page }) => {
  await knapsackSetup(page);
  await page.getByRole('button', { name: 'Decrypt with Trapdoor' }).click();
  const out = page.locator('#mh-output');
  await expect(out).toContainText('TRAPDOOR ROUTE');
  await expect(out).toContainText('recovered bits = 01101001');
  await expect(out).toContainText('remainder after the pass = 0 (must be 0: true)');
  await expect(out).toContainText('EXACT MATCH with the message that was sent');

  // The greedy pass agreeing with itself is not evidence. Re-encrypting the
  // recovered bits under the public weights is, and the page must show it.
  await expect(out).toContainText('Independent check, using the PUBLIC weights only');
  await expect(out).toContainText('equals the ciphertext S: true');
  const keys = (await page.locator('#mh-keys').textContent()) ?? '';
  const { weights, target } = readPublicInstance(keys);
  const shown = (((await out.textContent()) ?? '').match(/re-encrypting the recovered bits gives (\d+)/) ?? [])[1];
  expect(BigInt(shown ?? '0')).toBe(target);
  let sum = 0n;
  for (let i = 0; i < 8; i += 1) if ('01101001'[i] === '1') sum += weights[i];
  expect(sum).toBe(target);
});

test('the knapsack lattice attack recovers message bits from public data alone', async ({ page }) => {
  await knapsackSetup(page);
  const keys = (await page.locator('#mh-keys').textContent()) ?? '';
  const { weights, target } = readPublicInstance(keys);

  await page.getByRole('button', { name: 'Run LLL Attack (public data only)' }).click();
  const out = page.locator('#mh-output');
  await expect(out).toContainText('Lattice attack result: SUCCESS');
  await expect(out).toContainText(
    'Exact lattice postcheck: reducedBasis = U * inputBasis and det(U) = +/-1 -> true',
  );

  const text = (await out.textContent()) ?? '';
  // What the attacker was withheld is stated, and the claim is checked here by
  // recomputing the subset sum of the bits the page says it recovered.
  expect(text).toContain('withheld: the private sequence, the modulus, the multiplier');
  const recovered = (text.match(/bits = ([01]+)/) ?? [])[1] ?? '';
  expect(recovered).toHaveLength(8);
  let sum = 0n;
  for (let i = 0; i < 8; i += 1) if (recovered[i] === '1') sum += weights[i];
  expect(sum, 'the recovered bits must reproduce the ciphertext exactly').toBe(target);
  expect(text).toContain('EXACT MATCH with the sent message');

  // The two things this exhibit must never be read as claiming.
  expect(text).toContain("the original w, m and superincreasing a', or any equivalent decryption pair");
  expect(text).toContain("Shamir's different attack seeks usable decryption information");
});

test('a SUCCESS headline is never printed without the exact-sum verification', async ({ page }) => {
  await knapsackSetup(page);
  await page.getByRole('button', { name: 'Run LLL Attack (public data only)' }).click();
  const text = (await page.locator('#mh-output').textContent()) ?? '';
  if (/Lattice attack result: SUCCESS/.test(text)) {
    expect(text).toContain('Verified in exact integer arithmetic: sum(bits_i * a_i) == S  ->  true');
  }
  if (/Lattice attack result: FAILED/.test(text)) {
    expect(text).toContain('This is NOT a security result');
    expect(text).not.toContain('Lattice attack result: SUCCESS');
  }
});

test('changing the message retires the key, the lattice and the verdict', async ({ page }) => {
  await knapsackSetup(page);
  await page.getByRole('button', { name: 'Run LLL Attack (public data only)' }).click();
  await expect(page.locator('#mh-output')).toContainText('Lattice attack result:');

  // One keystroke in the message box invalidates the key, the ciphertext, the
  // lattice and the verdict together. A stale verdict beside changed inputs is
  // a number computed from something the reader is no longer looking at.
  await page.locator('#mh-bits').fill('11101001');

  await expect(page.locator('#mh-output')).toBeEmpty();
  await expect(page.locator('#mh-keys')).toBeEmpty();
  await expect(page.locator('#mh-basis')).toBeEmpty();
  await expect(page.locator('#mh-decrypt')).toBeDisabled();
  await expect(page.locator('#mh-attack')).toBeDisabled();
  await expect(page.locator('#mh-status')).toContainText('retired');
});

test('changing n or the scale also retires the displayed result', async ({ page }) => {
  for (const change of [
    async () => page.locator('#mh-n').selectOption('10'),
    async () => page.locator('#mh-scale').fill('9'),
  ]) {
    await knapsackSetup(page);
    await page.getByRole('button', { name: 'Decrypt with Trapdoor' }).click();
    await expect(page.locator('#mh-output')).toContainText('TRAPDOOR ROUTE');
    await change();
    await expect(page.locator('#mh-output')).toBeEmpty();
    await expect(page.locator('#mh-attack')).toBeDisabled();
  }
});

test('a malformed message is refused by name and generates nothing', async ({ page }) => {
  await page.locator('#mh-bits').fill('0110100');
  await page.getByRole('button', { name: 'Generate Knapsack Key' }).click();
  await expect(page.locator('#mh-status')).toContainText('Input error');
  await expect(page.locator('#mh-keys')).toBeEmpty();
  await expect(page.locator('#mh-attack')).toBeDisabled();

  await page.locator('#mh-bits').fill('0110100x');
  await page.getByRole('button', { name: 'Generate Knapsack Key' }).click();
  await expect(page.locator('#mh-status')).toContainText('Input error');
  await expect(page.locator('#mh-keys')).toBeEmpty();
});

test('an instance over the exact-arithmetic budget is refused, not attacked', async ({ page }) => {
  // The scale slider reaches settings whose Algorithm SV input bases exceed
  // the declared number[][] screen. They are refused before reduction.
  await page.locator('#lab-seed').fill('1234');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  await page.locator('#mh-scale').fill('20');
  await page.getByRole('button', { name: 'Generate Knapsack Key' }).click();
  await expect(page.locator('#mh-keys')).toContainText('within budget: false');
  await expect(page.locator('#mh-basis')).toContainText('not handed to LLL');
  await expect(page.locator('#mh-basis')).not.toContainText('basis eligible to be handed to LLL');

  await page.getByRole('button', { name: 'Run LLL Attack (public data only)' }).click();
  const out = page.locator('#mh-output');
  await expect(out).toContainText('REFUSED');
  await expect(out).toContainText('exceeds MAX_SAFE_INTEGER');
  // A refusal must never be dressed up as either verdict.
  await expect(out).not.toContainText('Lattice attack result: SUCCESS');
  await expect(out).not.toContainText('Lattice attack result: FAILED');
  await expect(page.locator('#mh-status')).toContainText('outside the exact-arithmetic budget');

  // The trapdoor route is unaffected: the scheme still works, the MODEL is what
  // ran out of exact integers.
  await page.getByRole('button', { name: 'Decrypt with Trapdoor' }).click();
  await expect(out).toContainText('equals the ciphertext S: true');
});

test('the all-one endpoint decrypts but is refused as outside Algorithm SV', async ({ page }) => {
  await page.locator('#lab-seed').fill('17');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  await page.locator('#mh-bits').fill('11111111');
  await page.getByRole('button', { name: 'Generate Knapsack Key' }).click();
  await expect(page.locator('#mh-basis')).toContainText('Algorithm SV basis not handed to LLL');
  await expect(page.locator('#mh-basis')).toContainText('published target domain');
  await expect(page.locator('#mh-basis')).not.toContainText('basis eligible to be handed to LLL');

  await page.getByRole('button', { name: 'Decrypt with Trapdoor' }).click();
  await expect(page.locator('#mh-output')).toContainText('recovered bits = 11111111');
  await expect(page.locator('#mh-output')).toContainText('EXACT MATCH with the message that was sent');

  await page.getByRole('button', { name: 'Run LLL Attack (public data only)' }).click();
  const out = page.locator('#mh-output');
  await expect(out).toContainText('REFUSED');
  await expect(out).toContainText('Algorithm SV requires 1 <= M < sum(a_i)');
  await expect(out).not.toContainText('Lattice attack result: SUCCESS');
  await expect(out).not.toContainText('Lattice attack result: FAILED');
});

test('the documented n=8 in-budget counterexample fails without implying security', async ({ page }) => {
  await page.locator('#lab-seed').fill('10');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  await page.locator('#mh-n').selectOption('8');
  await page.locator('#mh-scale').fill('1');
  await page.locator('#mh-bits').fill('00001100');
  await page.getByRole('button', { name: 'Generate Knapsack Key' }).click();
  await expect(page.locator('#mh-keys')).toContainText('within budget: true');

  await page.getByRole('button', { name: 'Decrypt with Trapdoor' }).click();
  await expect(page.locator('#mh-output')).toContainText('EXACT MATCH with the message that was sent');
  await page.getByRole('button', { name: 'Run LLL Attack (public data only)' }).click();
  const out = page.locator('#mh-output');
  await expect(out).toContainText('Lattice attack result: FAILED');
  await expect(out).toContainText('18 reduced rows inspected');
  await expect(out).toContainText('This is NOT a security result');
  await expect(out).not.toContainText('Lattice attack result: SUCCESS');
});

test('the complement pass is learner-visible on its pinned recovery', async ({ page }) => {
  await page.locator('#lab-seed').fill('5');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  await page.locator('#mh-n').selectOption('16');
  await page.locator('#mh-scale').fill('1');
  await page.locator('#mh-bits').fill('0110100101100101');
  await page.getByRole('button', { name: 'Generate Knapsack Key' }).click();
  await page.getByRole('button', { name: 'Run LLL Attack (public data only)' }).click();

  const out = page.locator('#mh-output');
  await expect(out).toContainText('Candidate read off pass 2');
  await expect(out).toContainText('Lattice attack result: SUCCESS');
  await expect(out).toContainText('EXACT MATCH with the sent message');
});

test('the pinned failure case fails, and is not reported as a security result', async ({ page }) => {
  // The recipe printed beside the controls, driven exactly as a reader would.
  await page.locator('#lab-seed').fill('30');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  await page.locator('#mh-n').selectOption('16');
  await page.locator('#mh-scale').fill('1');
  await page.locator('#mh-bits').fill('0110100101100101');
  await page.getByRole('button', { name: 'Generate Knapsack Key' }).click();
  await expect(page.locator('#mh-keys')).toContainText('within budget: true');

  await page.getByRole('button', { name: 'Run LLL Attack (public data only)' }).click();
  const out = page.locator('#mh-output');
  await expect(out).toContainText('Lattice attack result: FAILED');
  await expect(out).not.toContainText('Lattice attack result: SUCCESS');
  await expect(out).toContainText('This is NOT a security result');
  // A failure must still show the bounded search it actually performed.
  await expect(out).toContainText('34 reduced rows inspected');

  // And the scheme is untouched: the trapdoor decrypts the very instance the
  // attack could not break.
  await page.getByRole('button', { name: 'Decrypt with Trapdoor' }).click();
  await expect(out).toContainText('EXACT MATCH with the message that was sent');
  await expect(out).toContainText('equals the ciphertext S: true');
});

test('the failure recipe beside the controls refuses to generalise', async ({ page }) => {
  const hint = page.locator('#mh-hint');
  await expect(hint).toContainText('not a security result');
  await expect(hint).toContainText('a count, not a threshold');
  await expect(hint).toContainText('7 fail at k = 1');
  await expect(hint).toContainText('2 fail at k = 3');
  await expect(hint).toContainText('none fail at k = 5');
});

test('the knapsack exhibit is operable from the keyboard alone', async ({ page }) => {
  await page.locator('#lab-seed').fill('1234');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  const generate = page.locator('#mh-generate');
  await generate.focus();
  await expect(generate).toBeFocused();
  await page.keyboard.press('Enter');
  await expect(page.locator('#mh-keys')).toContainText('PUBLIC');
  const attack = page.locator('#mh-attack');
  await attack.focus();
  await expect(attack).toBeFocused();
  await page.keyboard.press('Enter');
  await expect(page.locator('#mh-output')).toContainText('PUBLIC LATTICE ROUTE');
});

test('the knapsack exhibit states its limits without being opened', async ({ page }) => {
  // These are the claims a reader must not have to go looking for, so they are
  // in always-visible prose rather than behind a disclosure.
  const notes = page.locator('#exhibit-6 .heuristic-note');
  await expect(notes.first()).toContainText('Historical and broken');
  await expect(notes.first()).toContainText('not Shamir');
  await expect(notes.first()).toContainText("usable pair that need not equal the encrypter's original trapdoor");
  await expect(notes.first()).toContainText('not a security result');
  await expect(notes.first()).toContainText('ML-KEM/Kyber');
  await expect(page.locator('#mh-limits')).toContainText('conditional on a shortest-vector oracle');
  await expect(page.locator('#mh-limits')).toContainText('does not display a density threshold');
  await expect(page.locator('#mh-limits')).toContainText('1 ≤ M < sum(a_i)');
  await expect(page.locator('#mh-limits')).toContainText('reducedBasis = U·inputBasis');
});

test('the knapsack panel reflows at 380px without horizontal overflow', async ({ page }) => {
  await page.setViewportSize({ width: 380, height: 900 });
  await knapsackSetup(page);
  await page.getByRole('button', { name: 'Run LLL Attack (public data only)' }).click();
  await expect(page.locator('#mh-output')).toContainText('PUBLIC LATTICE ROUTE');
  const overflow = await page.evaluate(
    () => document.documentElement.scrollWidth - window.innerWidth,
  );
  expect(overflow, 'the page must not scroll sideways at 380px').toBeLessThanOrEqual(1);
});

/* ---------------------------------------------------------------------- */
/* Exhibit 7 - Shamir's attack on the public key                            */
/* ---------------------------------------------------------------------- */

interface ShamirRaw {
  source: string;
  publicWeights: string[];
  curves: number;
  abortAt: number;
  outcome: string;
  accumulationPointCount: number;
  depthCounts: number[];
  refusal: string | null;
  ciphertext: string;
  sentBits: string;
  lagariasOdlyzko: { outcome: string; bits: string | null };
  trapdoor?: { multiplier: string; modulus: string; weights: string[] };
  designer?: { multiplier: string; modulus: string };
  sameAsDesigner?: boolean;
  everyMessage?: { tested: number; correct: number };
  decryptedBits?: string;
}

async function shamirRaw(page: import('@playwright/test').Page): Promise<ShamirRaw> {
  const text = (await page.locator('#sh-raw-json').textContent()) ?? '';
  expect(text.length, 'the raw JSON must be populated').toBeGreaterThan(0);
  return JSON.parse(text) as ShamirRaw;
}

/**
 * The definition of a trapdoor pair, written again here from scratch: W*a_i mod M positive,
 * strictly superincreasing, total below M. Shares no code with the page.
 */
function independentTrapdoor(weights: bigint[], w: bigint, m: bigint): bigint[] | null {
  const out: bigint[] = [];
  let total = 0n;
  for (const a of weights) {
    const t = (w * a) % m;
    if (t <= total) return null;
    out.push(t);
    total += t;
  }
  return total < m ? out : null;
}

/** Decrypt every n-bit message independently: encrypt with the public weights, greedy-decode. */
function independentEveryMessage(weights: bigint[], w: bigint, m: bigint, trap: bigint[]): number {
  let correct = 0;
  for (let mask = 0; mask < 1 << weights.length; mask += 1) {
    let c = 0n;
    for (let i = 0; i < weights.length; i += 1) if ((mask >> i) & 1) c += weights[i];
    let r = (w * c) % m;
    let back = 0;
    for (let i = weights.length - 1; i >= 0; i -= 1) {
      if (r >= trap[i]) {
        r -= trap[i];
        back |= 1 << i;
      }
    }
    if (back === mask && r === 0n) correct += 1;
  }
  return correct;
}

async function runShamir(page: import('@playwright/test').Page, curves: string, abortAt: string): Promise<void> {
  await page.locator('#sh-curves').selectOption(curves);
  await page.locator('#sh-abort').selectOption(abortAt);
  await page.getByRole('button', { name: "Run Shamir's Attack (public key only)" }).click();
  await expect(page.locator('#sh-headline')).not.toBeEmpty();
}

test('the Shamir exhibit ships locked and sits between Exhibit 6 and the Challenge', async ({ page }) => {
  await expect(page.locator('#sh-run')).toBeDisabled();
  await expect(page.locator('#sh-use-ex6')).toBeDisabled();
  await expect(page.locator('#sh-output')).toBeEmpty();
  await expect(page.locator('#sh-verdict')).toBeHidden();
  const strip = page.locator('.exhibit-strip-item');
  await expect(strip).toHaveCount(8);
  await expect(strip.nth(6)).toHaveAttribute('href', '#exhibit-7');
  await expect(strip.nth(6)).toContainText('07');
  await expect(strip.nth(7)).toHaveAttribute('href', '#challenge');
  await expect(strip.nth(7)).toContainText('08');
  // Generating in Exhibit 6 unlocks the hand-over button.
  await knapsackSetup(page);
  await expect(page.locator('#sh-use-ex6')).toBeEnabled();
});

test("Shamir's trapdoor for the 1978 paper key decrypts everything and is not the designer's key", async ({ page }) => {
  // 4.1d: the fixture is reached through the UI ...
  await page.getByRole('button', { name: "Load the 1978 paper's n=5 key" }).click();
  await expect(page.locator('#sh-curves')).toHaveValue('4');
  await expect(page.locator('#sh-abort')).toHaveValue('1000');
  await page.getByRole('button', { name: "Run Shamir's Attack (public key only)" }).click();

  // ... every check the page renders is green ...
  const checks = page.locator('#sh-checks li');
  await expect(checks).toHaveCount(4);
  await expect(page.locator('#sh-checks li[data-enforced="false"]')).toHaveCount(0);
  await expect(page.locator('#sh-checks li[data-enforced="true"]')).toHaveCount(4);
  await expect(page.locator('#sh-headline')).toHaveText("DECRYPTS EVERY MESSAGE - AND IS NOT THE DESIGNER'S KEY");

  // ... and the limitation is on screen in that state, not behind a disclosure.
  const negative = page.locator('#sh-negative');
  await expect(negative).toBeVisible();
  await expect(negative).toContainText("What keeping the designer's pair secret did not buy");
  await expect(negative).toContainText('(3950, 8443) was never found');
  await expect(negative).toContainText('never rested on that particular pair');

  // Independent re-derivation from the raw data.
  const raw = await shamirRaw(page);
  const weights = raw.publicWeights.map(BigInt);
  // Merkle and Hellman 1978, p. 526, as printed: the input is the paper's key.
  expect(weights).toEqual([5457n, 1663n, 216n, 6013n, 7439n]);
  const w = BigInt(raw.trapdoor!.multiplier);
  const m = BigInt(raw.trapdoor!.modulus);
  // From scripts/shamir-kat.py, the separate brute force: (W*, M*) = (611, 653).
  expect([w, m]).toEqual([611n, 653n]);
  const trap = independentTrapdoor(weights, w, m);
  expect(trap, 'the pair must satisfy the definition when re-checked here').not.toBeNull();
  expect(trap!.map(String)).toEqual(raw.trapdoor!.weights);
  expect(independentEveryMessage(weights, w, m, trap!)).toBe(32);
  expect(raw.everyMessage).toEqual({ tested: 32, correct: 32 });
  // The paper's own ciphertext 15115 and its printed bits x1..x5 = 0,1,0,1,1.
  expect(raw.ciphertext).toBe('15115');
  expect(raw.decryptedBits).toBe('01011');
  // Not the designer's pair, which is a trapdoor too.
  expect(raw.designer).toEqual({ multiplier: '3950', modulus: '8443' });
  expect(raw.sameAsDesigner).toBe(false);
  expect(independentTrapdoor(weights, 3950n, 8443n)).not.toBeNull();
  // And no smaller modulus admits any trapdoor at all (one assertion over the whole search).
  const smaller: string[] = [];
  for (let mm = 2n; mm < m; mm += 1n) {
    for (let ww = 1n; ww < mm; ww += 1n) {
      if (independentTrapdoor(weights, ww, mm) !== null) smaller.push(`(${ww}, ${mm})`);
    }
  }
  expect(smaller, 'no trapdoor pair may have a modulus below M*').toEqual([]);
});

test("Shamir's trapdoor for Exhibit 6's seeded key is re-derived independently", async ({ page }) => {
  await knapsackSetup(page);
  const keys = (await page.locator('#mh-keys').textContent()) ?? '';
  const { weights, target } = readPublicInstance(keys);
  const designerW = (keys.match(/w\^-1 mod m = (\d+)/) ?? [])[1];
  const designerM = (keys.match(/m {2}= (\d+)/) ?? [])[1];
  await page.getByRole('button', { name: "Use Exhibit 6's key" }).click();
  await runShamir(page, '5', '100');
  await expect(page.locator('#sh-headline')).toHaveText("DECRYPTS EVERY MESSAGE - AND IS NOT THE DESIGNER'S KEY");

  const raw = await shamirRaw(page);
  expect(raw.publicWeights).toEqual(weights.map(String));
  expect(raw.ciphertext).toBe(target.toString());
  const w = BigInt(raw.trapdoor!.multiplier);
  const m = BigInt(raw.trapdoor!.modulus);
  // From scripts/shamir-kat.py: the smallest trapdoor pair for this key is (3509, 18789).
  expect([w, m]).toEqual([3509n, 18789n]);
  const trap = independentTrapdoor(weights, w, m);
  expect(trap).not.toBeNull();
  expect(independentEveryMessage(weights, w, m, trap!)).toBe(256);
  // The message Exhibit 6 sent, read back with the recovered pair, here in the test.
  let r = (w * target) % m;
  const bits = new Array(8).fill('0');
  for (let i = 7; i >= 0; i -= 1) {
    if (r >= trap![i]) {
      r -= trap![i];
      bits[i] = '1';
    }
  }
  expect(bits.join('')).toBe('01101001');
  expect(r).toBe(0n);
  // The designer's pair printed in Exhibit 6 is a different trapdoor.
  expect(raw.designer).toEqual({ multiplier: designerW, modulus: designerM });
  expect(`${designerW}/${designerM}`).not.toBe(`${w}/${m}`);
  expect(independentTrapdoor(weights, BigInt(designerW!), BigInt(designerM!))).not.toBeNull();
  // Accumulation points at l = 2..6, from the independent count in scripts/shamir-kat.py.
  expect(raw.depthCounts).toEqual([34680, 1866, 226, 47, 15]);
});

test('Shamir aborts at k accumulation points and reports no trapdoor', async ({ page }) => {
  await knapsackSetup(page);
  await page.getByRole('button', { name: "Use Exhibit 6's key" }).click();
  await runShamir(page, '4', '100');
  await expect(page.locator('#sh-headline')).toContainText('ABORTED - 226 accumulation points');
  await expect(page.locator('#sh-checks li')).toHaveCount(0);
  await expect(page.locator('#sh-negative')).toBeHidden();
  await expect(page.locator('#sh-status')).toContainText('not a security result');
  await expect(page.locator('#sh-output')).toContainText('Part 2 is not run, and no trapdoor is reported');
  const raw = await shamirRaw(page);
  expect(raw.outcome).toBe('aborted');
  expect(raw.accumulationPointCount).toBe(226);
  expect(raw.trapdoor).toBeUndefined();
});

test('Shamir refuses a key whose a_1 is over the scan budget, by name', async ({ page }) => {
  await page.locator('#lab-seed').fill('1');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  await page.locator('#mh-n').selectOption('16');
  await page.locator('#mh-scale').fill('20');
  await page.getByRole('button', { name: 'Generate Knapsack Key' }).click();
  await expect(page.locator('#mh-keys')).toContainText('PUBLIC');
  await page.getByRole('button', { name: "Use Exhibit 6's key" }).click();
  await runShamir(page, '4', '100');
  await expect(page.locator('#sh-headline')).toHaveText('REFUSED - no trapdoor was searched for.');
  await expect(page.locator('#sh-output')).toContainText('scan budget');
  await expect(page.locator('#sh-output')).toContainText("Lenstra's integer programming algorithm");
  const raw = await shamirRaw(page);
  expect(raw.outcome).toBe('refused');
  expect(BigInt(raw.publicWeights[0]) > 1n << 24n).toBe(true);
  expect(raw.trapdoor).toBeUndefined();
});

test("Shamir succeeds on the key where Lagarias-Odlyzko failed, and says when it found the designer's pair", async ({ page }) => {
  await page.locator('#lab-seed').fill('30');
  await page.getByRole('button', { name: 'Apply seed' }).click();
  await page.locator('#mh-n').selectOption('16');
  await page.locator('#mh-scale').fill('1');
  await page.locator('#mh-bits').fill('0110100101100101');
  await page.getByRole('button', { name: 'Generate Knapsack Key' }).click();
  const keys = (await page.locator('#mh-keys').textContent()) ?? '';
  const { weights } = readPublicInstance(keys);
  const designerM = (keys.match(/m {2}= (\d+)/) ?? [])[1];
  await page.getByRole('button', { name: "Use Exhibit 6's key" }).click();
  await runShamir(page, '4', '100');

  await expect(page.locator('#sh-c-lo')).toHaveText('No verified candidate for this ciphertext');
  await expect(page.locator('#sh-c-shamir')).toHaveText('Decrypted 65536 of 65536 messages with one recovered pair');
  await expect(page.locator('#sh-checks li[data-enforced="false"]')).toHaveCount(0);
  // On this key the smallest trapdoor is the designer's own, and the page must say so
  // rather than print the usual "not the designer's key".
  await expect(page.locator('#sh-headline')).toHaveText("DECRYPTS EVERY MESSAGE - and here it IS the designer's pair");
  await expect(page.locator('#sh-negative')).toContainText('a property of this key, not of the attack');
  const raw = await shamirRaw(page);
  expect(raw.lagariasOdlyzko.outcome).toBe('no-candidate');
  expect(raw.sameAsDesigner).toBe(true);
  expect(raw.trapdoor!.modulus).toBe(designerM);
  const w = BigInt(raw.trapdoor!.multiplier);
  const m = BigInt(raw.trapdoor!.modulus);
  // From scripts/shamir-kat.py.
  expect([w, m]).toEqual([73147n, 193452n]);
  expect(independentTrapdoor(weights, w, m)).not.toBeNull();
});

test("changing Exhibit 6's key retires Exhibit 7's verdict", async ({ page }) => {
  await knapsackSetup(page);
  await page.getByRole('button', { name: "Use Exhibit 6's key" }).click();
  await runShamir(page, '5', '100');
  await expect(page.locator('#sh-output')).toContainText('RECOVERED TRAPDOOR PAIR');
  await page.locator('#mh-bits').fill('11101001');
  await expect(page.locator('#sh-output')).toBeEmpty();
  await expect(page.locator('#sh-verdict')).toBeHidden();
  await expect(page.locator('#sh-raw-json')).toBeEmpty();
  await expect(page.locator('#sh-run')).toBeDisabled();
  await expect(page.locator('#sh-status')).toContainText('retired');
});

test('changing l retires the Shamir verdict, and re-selecting the same l does not', async ({ page }) => {
  await knapsackSetup(page);
  await page.getByRole('button', { name: "Use Exhibit 6's key" }).click();
  await runShamir(page, '5', '100');
  await expect(page.locator('#sh-output')).toContainText('RECOVERED TRAPDOOR PAIR');
  // No-op guard: the same value again changes nothing.
  await page.locator('#sh-curves').selectOption('5');
  await expect(page.locator('#sh-output')).toContainText('RECOVERED TRAPDOOR PAIR');
  await page.locator('#sh-curves').selectOption('6');
  await expect(page.locator('#sh-output')).toBeEmpty();
  await expect(page.locator('#sh-verdict')).toBeHidden();
  await expect(page.locator('#sh-status')).toContainText('Previous Shamir verdict retired');
  // The key itself stays loaded, so the run can be repeated at the new l.
  await expect(page.locator('#sh-run')).toBeEnabled();
});

test('the Shamir exhibit states its substitution and limits without being opened', async ({ page }) => {
  const sub = page.locator('#sh-substitution');
  await expect(sub).toBeVisible();
  await expect(sub).toContainText("does not run Lenstra's algorithm");
  await expect(sub).toContainText('refuses any a_1 above 2^24');
  await expect(sub).toContainText('says nothing about the cost of the real attack');
  const threat = page.locator('#sh-threat');
  await expect(threat).toContainText('public weights and nothing else');
  await expect(threat).toContainText('multi-iteration');
  await expect(threat).toContainText('Historical and broken');
});
