// Node.js 18+  |  Run with: node check.mjs
// Two finite checks for Sections 2 and 3 of note.zh.md. No dependencies.
import assert from 'node:assert/strict';

function factorial(n) {
  let f = 1;
  for (let i = 2; i <= n; ++i) f *= i;
  return f;
}
function choose(n, k) {
  return factorial(n) / (factorial(k) * factorial(n - k));
}

// Enumerate the words in the support of F_D^n having the target types.
// Each letter is a triple (x,y,z). Symbols in these examples are single digits.
function checkTypes(D, m, l) {
  const n = D * m;
  const letters = [[0, 0, 0], [0, 2, 1], [1, 1, 1]];
  const left = [m, l, m - l];
  for (let i = 2; i < D; ++i) {
    letters.push([i, 1, i]);
    left.push(m);
  }
  const M = choose(n, m + l), s = choose(m + l, l);
  const r = factorial(n - m - l) / (factorial(m - l) * factorial(m) ** (D - 2));
  const d = choose(m, l), N = factorial(n) / factorial(m) ** D;
  const blocks = new Map(), outputs = new Map();
  const example = D === 3 && m === 2 && l === 1;
  const terms = [];
  function visit(x, y, z, mask) {
    if (x.length < n) {
      for (let i = 0; i < letters.length; ++i) {
        if (!left[i]) continue;
        const [a, b, c] = letters[i];
        --left[i];
        visit(x + a, y + b, z + c, mask + (a === 0 ? '1' : '0'));
        ++left[i];
      }
      return;
    }
    assert.equal(mask, y.replace(/1/g, '_').replace(/[02]/g, '1').replace(/_/g, '0'));
    if (!blocks.has(mask)) blocks.set(mask, {
      id: blocks.size + 1, X: new Set(), Y: new Set(), Z: new Set()
    });
    const block = blocks.get(mask);
    block.X.add(x);
    block.Y.add(y);
    assert(!block.Z.has(z));  // no two pairs in one block share an output
    block.Z.add(z);
    if (!outputs.has(z)) outputs.set(z, []);
    outputs.get(z).push(block.id);
    if (example) terms.push([x, y, z, block.id]);
  }
  visit('', '', '', '');
  assert.equal(blocks.size, M);
  assert.equal(outputs.size, N);
  for (const block of blocks.values()) {
    assert.equal(block.X.size, r);
    assert.equal(block.Y.size, s);
    assert.equal(block.Z.size, r * s);
  }
  for (const ids of outputs.values()) assert.equal(ids.length, d);
  assert.equal(M * r * s, N * d);
  console.log('Pass (D,m,l) =', [D,m,l], {M,r,s,d,N});
  if (example) return {terms, outputs};
}

// In the example d=2 and the new dot product has length 2.
// Use block labels 1,...,20 and evaluation points 21,22,23.
// Each monomial is indexed by an x word, its new index i, a y word,
// its new index j, an output word, and the block reading that output.
function checkInterpolation({terms, outputs}, prime) {
  const mod = a => ((a % prime) + prime) % prime;
  function inverse(a) {
    for (let b = 1; b < prime; ++b) if (mod(a * b) === 1) return b;
    throw Error('Non-invertible denominator');
  }
  function add(map, key, coeff) {
    const next = mod((map.get(key) || 0) + coeff);
    if (next) map.set(key, next);
    else map.delete(key);
  }
  const beta = [21,22,23];
  const powers = [new Map(), new Map(), new Map()], target = new Map();
  for (const [x,y,z,b] of terms) {
    for (const i of [0,1]) add(target, [x,i,y,i,z,b].join('/'), 1);
    for (const h of beta) {
      const [k,t] = beta.filter(v => v !== h);
      const invDen = inverse((h-k) * (h-t));
      // X has powers (1,0) of epsilon; Y has powers (0,1).
      const X = [1, mod(h-b)];
      const Y = [mod((b-k) * (b-t) * invDen), mod((2*b-k-t) * invDen)];
      for (const c of outputs.get(z)) {
        const other = outputs.get(z).find(a => a !== c);
        const Z = mod((h-other) * inverse(c-other));
        for (const i of [0,1]) for (const j of [0,1]) {
          add(powers[1-i+j], [x,i,y,j,z,c].join('/'), X[i]*Y[j]*Z);
        }
      }
    }
  }
  assert.equal(target.size, 360);
  assert.equal(powers[0].size, 0);
  assert.deepEqual(powers[1], target);
  console.log('Pass over F_' + prime + '  constant term zero, 360 matching linear terms');
}
const example = checkTypes(3,2,1);
for (const args of [[3,3,1],[3,3,2],[4,2,1],[5,2,1]]) checkTypes(...args);
for (const p of [29,101,1009]) checkInterpolation(example, p);
