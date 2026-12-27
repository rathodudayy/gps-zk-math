const assert = require('assert');
const { COPRIME_240, sampleGPS240 } = require('../js/gps240_qmc');

const WAD = 1000000000000000000n;
const LN2_WAD = 693147180559945309n;
const H_WAD = 43321698784996581n;

function isqrt16(x) {
  let r = 16n;
  while ((r + 1n) * (r + 1n) <= x) r += 1n;
  return r;
}

// 1. Verify GexpZK16 across 1,600 points in [0, ln(2)*WAD)
const EXP_ANCHOR = [];
for (let i = 0; i < 16; i++) {
  EXP_ANCHOR.push(BigInt(Math.round(Math.exp((i * Math.log(2)) / 16) * 1e18)));
}

function gexp16(rWad) {
  const idx = Number(rWad / H_WAD);
  const clamped = idx > 15 ? 15 : idx;
  const delta = rWad - BigInt(clamped) * H_WAD;

  const b0 = BigInt((clamped >> 0) & 1), b1 = BigInt((clamped >> 1) & 1);
  const b2 = BigInt((clamped >> 2) & 1), b3 = BigInt((clamped >> 3) & 1);
  const p01 = b0 * b1, p23 = b2 * b3;
  const L = [];
  for (let i = 0; i < 4; i++) {
    const a0 = EXP_ANCHOR[i], a1 = EXP_ANCHOR[i + 4], a2 = EXP_ANCHOR[i + 8], a3 = EXP_ANCHOR[i + 12];
    L.push(a0 + (a1 - a0) * b2 + (a2 - a0) * b3 + (a0 - a1 - a2 + a3) * p23);
  }
  const anchor = L[0] + (b0 - p01) * (L[1] - L[0]) + (b1 - p01) * (L[2] - L[0]) + p01 * (L[3] - L[0]);
  assert.strictEqual(anchor, EXP_ANCHOR[clamped]);

  const num = anchor * (2n * WAD + delta);
  const den = 2n * WAD - delta;
  const q = num / den;
  const e = num % den;
  assert.strictEqual(q * den + e, num);
  assert(e >= 0n && e < den);
  return q;
}

let maxExpRelErrPct = 0;
for (let i = 0; i < 1600; i++) {
  const rWad = (BigInt(i) * (LN2_WAD - 1n)) / 1600n;
  const approx = Number(gexp16(rWad)) / 1e18;
  const exact = Math.exp(Number(rWad) / 1e18);
  const relErrPct = (Math.abs(approx - exact) / exact) * 100;
  if (relErrPct > maxExpRelErrPct) maxExpRelErrPct = relErrPct;
}
assert(maxExpRelErrPct < 0.001, `GexpZK error too high: ${maxExpRelErrPct}`);
console.log(`PASS [Gexp-ZK]: 1,600/1,600 points in [0, ln 2) verified. Max rel error = ${maxExpRelErrPct.toFixed(6)}%`);

// 2. Verify GnormZKChamber16 (1/sqrt(u)) across all 768 integers in [256, 1023]
const INV_SQRT_ANCHOR = [];
for (let S = 16; S <= 31; S++) {
  INV_SQRT_ANCHOR.push(BigInt(Math.round(1e18 / S)));
}

function gnorm16(uNum) {
  const u = BigInt(uNum);
  const S = isqrt16(u);
  const Ssq = S * S;
  const idx = Number(S - 16n);
  const b0 = BigInt((idx >> 0) & 1), b1 = BigInt((idx >> 1) & 1);
  const b2 = BigInt((idx >> 2) & 1), b3 = BigInt((idx >> 3) & 1);
  const p01 = b0 * b1, p23 = b2 * b3;
  const L = [];
  for (let i = 0; i < 4; i++) {
    const a0 = INV_SQRT_ANCHOR[i], a1 = INV_SQRT_ANCHOR[i + 4], a2 = INV_SQRT_ANCHOR[i + 8], a3 = INV_SQRT_ANCHOR[i + 12];
    L.push(a0 + (a1 - a0) * b2 + (a2 - a0) * b3 + (a0 - a1 - a2 + a3) * p23);
  }
  const anchor = L[0] + (b0 - p01) * (L[1] - L[0]) + (b1 - p01) * (L[2] - L[0]) + p01 * (L[3] - L[0]);
  assert.strictEqual(anchor, INV_SQRT_ANCHOR[idx]);

  const num = anchor * (3n * Ssq + u);
  const den = 3n * u + Ssq;
  assert(den < 4096n);
  const q = num / den;
  const e = num % den;
  assert.strictEqual(q * den + e, num);
  assert(e >= 0n && e < den);
  return q;
}

let maxNormRelErrPct = 0;
for (let u = 256; u <= 1023; u++) {
  const approx = Number(gnorm16(u)) / 1e18;
  const exact = 1 / Math.sqrt(u);
  const relErrPct = (Math.abs(approx - exact) / exact) * 100;
  if (relErrPct > maxNormRelErrPct) maxNormRelErrPct = relErrPct;
}
assert(maxNormRelErrPct < 0.008, `GnormZK error too high: ${maxNormRelErrPct}`);
console.log(`PASS [Gnorm-ZK]: 768/768 inputs in [256, 1023] verified. Max rel error = ${maxNormRelErrPct.toFixed(6)}%`);

// 3. Verify Gpow-ZK composition (x^y via Glog + Gexp)
const LOG_ANCHOR = [];
for (let S = 16; S <= 31; S++) LOG_ANCHOR.push(BigInt(Math.round(2 * Math.log(S) * 1e18)));
function glog16Small(uNum) {
  const u = BigInt(uNum), S = isqrt16(u), Ssq = S * S;
  return LOG_ANCHOR[Number(S - 16n)] + (2n * WAD * (u - Ssq)) / (u + Ssq);
}
function gpowSmall(u, yFloat) {
  const lnu = glog16Small(u);
  const prod = (lnu * BigInt(Math.round(yFloat * 1e18))) / WAD;
  const k = prod / LN2_WAD;
  const r = prod % LN2_WAD;
  return Number(gexp16(r) << k) / 1e18;
}
const powTest = gpowSmall(300, 0.5);
const powExact = Math.sqrt(300);
const powErrPct = (Math.abs(powTest - powExact) / powExact) * 100;
assert(powErrPct < 0.01);
console.log(`PASS [Gpow-ZK]: 300^0.5 = ${powTest.toFixed(6)} vs ${powExact.toFixed(6)} (${powErrPct.toFixed(6)}% rel error)`);

// 4. Verify GPS-240 deterministic QMC sampler
assert.strictEqual(COPRIME_240.length, 64);
const pts1 = sampleGPS240(256);
const pts2 = sampleGPS240(256);
assert.deepStrictEqual(pts1, pts2);
const uniqueX = new Set(pts1.map(p => p.xNum)).size;
assert.strictEqual(uniqueX, 256);
console.log(`PASS [GPS-240]: phi(240) = 64 = 8^2 slots, 256/256 unique deterministic QMC points verified.`);
