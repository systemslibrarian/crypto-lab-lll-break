import assert from 'node:assert/strict';
import test from 'node:test';
import { dot, gramSchmidt, lovaszCondition } from '../src/lattice.ts';
import { lllReduce } from '../src/lll.ts';

test('the second worksheet example passes the Lovasz check', () => {
  const basis = [[1, 9], [10, 0]];
  const { gso, mu } = gramSchmidt(basis);
  assert.equal(0.75 * dot(gso[0], gso[0]), 61.5);
  assert.equal(dot(basis[1], basis[1]), 100);
  assert.equal(lovaszCondition(gso, mu, 0, 0.75), true);
});

test('the classic example gives the two basis rows in the answer key', () => {
  const basis = [[19, 2], [7, 1]];
  const result = lllReduce(basis);
  assert.equal(result.swapCount, 2);
  assert.deepEqual(result.reducedBasis, [[-2, -1], [1, -2]]);
  assert.deepEqual(result.transform, [[1, -3], [3, -8]]);
  const [[a, b], [c, d]] = result.transform;
  assert.equal(a * d - b * c, 1);
});
