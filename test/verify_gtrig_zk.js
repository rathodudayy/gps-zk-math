const assert = require('assert');

const WAD = 1000000000000000000n;
const PI_OVER_2_WAD = 1570796326794896619n;
const H_TRIG = 98174770424681038n; // floor(pi/2 * 1e18 / 16)
const LN2_WAD = 693147180559945309n;
const H_EXP = 43321698784996581n;

const SIN_ANCHOR = [
  0n, 98017140329560608n, 195090322016128256n, 290284677254462400n,
  382683432365089792n, 471396736825997632n, 555570233019602304n, 634393284163645440n,
  707106781186547456n, 773010453362737024n, 831469612302545280n, 881921264348355072n,
  923879532511286912n, 956940335732208896n, 980785280403230464n, 995184726672196992n
];

const COS_ANCHOR = [
  1000000000000000000n, 995184726672196992n, 980785280403230464n, 956940335732208768n,
  923879532511286784n,  881921264348355072n, 831469612302545280n, 773010453362737024n,
  707106781186547584n,  634393284163645440n, 555570233019602304n, 471396736825997568n,
  382683432365089600n,  290284677254462336n, 195090322016128320n, 98017140329560544n
];

function bilinearLookup(idx, table) {
  const b0 = BigInt((idx >> 0) & 1), b1 = BigInt((idx >> 1) & 1);
  const b2 = BigInt((idx >> 2) & 1), b3 = BigInt((idx >> 3) & 1);
  const p01 = b0 * b1, p23 = b2 * b3;
  const L = [];
  for (let i = 0; i < 4; i++) {
    const a0 = table[i], a1 = table[i + 4], a2 = table[i + 8], a3 = table[i + 12];
    L.push(a0 + (a1 - a0) * b2 + (a2 - a0) * b3 + (a0 - a1 - a2 + a3) * p23);
  }
  return L[0] + (b0 - p01) * (L[1] - L[0]) + (b1 - p01) * (L[2] - L[0]) + p01 * (L[3] - L[0]);
}

function decomposeTheta(thetaWad) {
  let idx = Number(thetaWad / H_TRIG);
  if (idx > 15) idx = 15;
  const delta = thetaWad - BigInt(idx) * H_TRIG;
  assert(idx >= 0 && idx < 16, 'idx out of 4-bit range');
  assert(delta >= 0n && delta < (1n << 57n), 'delta out of 57-bit range');
  assert.strictEqual(BigInt(idx) * H_TRIG + delta, thetaWad);
  const sin0 = bilinearLookup(idx, SIN_ANCHOR);
  const cos0 = bilinearLookup(idx, COS_ANCHOR);
  assert.strictEqual(sin0, SIN_ANCHOR[idx]);
  assert.strictEqual(cos0, COS_ANCHOR[idx]);
  return { idx, delta, sin0, cos0 };
}

function gtrigPade11(thetaWad) {
  const { delta, sin0, cos0 } = decomposeTheta(thetaWad);
  const d2 = delta * delta;
  const den = 4n * WAD * WAD + d2;
  assert(den < (1n << 122n), 'Pade-[1/1] den exceeds 122-bit range');

  const cDelta = 4n * WAD * WAD - d2;
  const sDelta = 4n * WAD * delta;
  const sinNum = sin0 * cDelta + cos0 * sDelta;
  const cosNum = cos0 * cDelta - sin0 * sDelta;
  assert(cosNum >= 0n, 'cosNum negative');

  const qSin = sinNum / den;
  const eSin = sinNum % den;
  assert.strictEqual(qSin * den + eSin, sinNum);
  assert(eSin >= 0n && eSin < den);

  const qCos = cosNum / den;
  const eCos = cosNum % den;
  assert.strictEqual(qCos * den + eCos, cosNum);
  assert(eCos >= 0n && eCos < den);

  return { sinWad: qSin, cosWad: qCos };
}

function gtrigPade22(thetaWad) {
  const { delta, sin0, cos0 } = decomposeTheta(thetaWad);

  const d2Raw = delta * delta;
  const d2 = d2Raw / WAD;
  const eD2 = d2Raw % WAD;
  assert.strictEqual(d2 * WAD + eD2, d2Raw);
  assert(eD2 >= 0n && eD2 < WAD && WAD < (1n << 60n));

  const d4Raw = d2 * d2;
  const d4 = d4Raw / WAD;
  const eD4 = d4Raw % WAD;
  assert.strictEqual(d4 * WAD + eD4, d4Raw);
  assert(eD4 >= 0n && eD4 < WAD);

  const sDeltaRaw = delta * (144n * WAD - 12n * d2);
  const sDelta = sDeltaRaw / WAD;
  const eSDelta = sDeltaRaw % WAD;
  assert.strictEqual(sDelta * WAD + eSDelta, sDeltaRaw);
  assert(eSDelta >= 0n && eSDelta < WAD);

  const cDelta = 144n * WAD - 60n * d2 + d4;
  const den = 144n * WAD + 12n * d2 + d4;
  assert(den < (1n << 68n), 'Pade-[2/2] den exceeds 68-bit range');

  const sinNum = sin0 * cDelta + cos0 * sDelta;
  const cosNum = cos0 * cDelta - sin0 * sDelta;
  assert(cosNum >= 0n, 'cosNum negative');

  const qSin = sinNum / den;
  const eSin = sinNum % den;
  assert.strictEqual(qSin * den + eSin, sinNum);
  assert(eSin >= 0n && eSin < den);

  const qCos = cosNum / den;
  const eCos = cosNum % den;
  assert.strictEqual(qCos * den + eCos, cosNum);
  assert(eCos >= 0n && eCos < den);

  return { sinWad: qSin, cosWad: qCos };
}

// 1. Exhaustive 1,600-point test across [0, pi/2)
const stats = {
  p11: { maxAbsSin: 0, maxAbsCos: 0, maxRelSinPct: 0, maxRelCosPct: 0, maxPythErr: 0 },
  p22: { maxAbsSin: 0, maxAbsCos: 0, maxRelSinPct: 0, maxRelCosPct: 0, maxPythErr: 0 }
};

for (let i = 0; i < 1600; i++) {
  const thetaWad = (BigInt(i) * PI_OVER_2_WAD) / 1600n;
  const theta = Number(thetaWad) / 1e18;
  const exactSin = Math.sin(theta);
  const exactCos = Math.cos(theta);

  const r11 = gtrigPade11(thetaWad);
  const s11 = Number(r11.sinWad) / 1e18;
  const c11 = Number(r11.cosWad) / 1e18;
  stats.p11.maxAbsSin = Math.max(stats.p11.maxAbsSin, Math.abs(s11 - exactSin));
  stats.p11.maxAbsCos = Math.max(stats.p11.maxAbsCos, Math.abs(c11 - exactCos));
  if (exactSin > 0) stats.p11.maxRelSinPct = Math.max(stats.p11.maxRelSinPct, (Math.abs(s11 - exactSin) / exactSin) * 100);
  if (exactCos > 0) stats.p11.maxRelCosPct = Math.max(stats.p11.maxRelCosPct, (Math.abs(c11 - exactCos) / exactCos) * 100);
  stats.p11.maxPythErr = Math.max(stats.p11.maxPythErr, Math.abs(s11 * s11 + c11 * c11 - 1));

  const r22 = gtrigPade22(thetaWad);
  const s22 = Number(r22.sinWad) / 1e18;
  const c22 = Number(r22.cosWad) / 1e18;
  stats.p22.maxAbsSin = Math.max(stats.p22.maxAbsSin, Math.abs(s22 - exactSin));
  stats.p22.maxAbsCos = Math.max(stats.p22.maxAbsCos, Math.abs(c22 - exactCos));
  if (exactSin > 0) stats.p22.maxRelSinPct = Math.max(stats.p22.maxRelSinPct, (Math.abs(s22 - exactSin) / exactSin) * 100);
  if (exactCos > 0) stats.p22.maxRelCosPct = Math.max(stats.p22.maxRelCosPct, (Math.abs(c22 - exactCos) / exactCos) * 100);
  stats.p22.maxPythErr = Math.max(stats.p22.maxPythErr, Math.abs(s22 * s22 + c22 * c22 - 1));
}

assert(stats.p11.maxAbsSin < 8e-5, `Pade-[1/1] sin abs err too high: ${stats.p11.maxAbsSin}`);
assert(stats.p11.maxAbsCos < 8e-5, `Pade-[1/1] cos abs err too high: ${stats.p11.maxAbsCos}`);
assert(stats.p22.maxAbsSin < 2e-8, `Pade-[2/2] sin abs err too high: ${stats.p22.maxAbsSin}`);
assert(stats.p22.maxAbsCos < 2e-8, `Pade-[2/2] cos abs err too high: ${stats.p22.maxAbsCos}`);

console.log(
  `PASS [Gtrig-ZK Pade-[1/1]]: 1,600/1,600 points in [0, pi/2) verified. ` +
  `Max abs err: sin=${stats.p11.maxAbsSin.toExponential(3)}, cos=${stats.p11.maxAbsCos.toExponential(3)}, ` +
  `max |sin^2+cos^2-1|=${stats.p11.maxPythErr.toExponential(3)}`
);
console.log(
  `PASS [Gtrig-ZK Pade-[2/2]]: 1,600/1,600 points in [0, pi/2) verified. ` +
  `Max abs err: sin=${stats.p22.maxAbsSin.toExponential(3)}, cos=${stats.p22.maxAbsCos.toExponential(3)}, ` +
  `max |sin^2+cos^2-1|=${stats.p22.maxPythErr.toExponential(3)} ` +
  `(max rel: sin=${stats.p22.maxRelSinPct.toFixed(6)}%, cos=${stats.p22.maxRelCosPct.toFixed(6)}%)`
);

// 2. Verify ZK-ML Combined RMSNorm + Softmax witness logic (N = 4)
const EXP_ANCHOR = [];
for (let i = 0; i < 16; i++) EXP_ANCHOR.push(BigInt(Math.round(Math.exp((i * Math.log(2)) / 16) * 1e18)));
const INV_SQRT_ANCHOR = [];
for (let S = 16; S <= 31; S++) INV_SQRT_ANCHOR.push(BigInt(Math.round(1e18 / S)));

function gexp16(rWad) {
  const idx = Number(rWad / H_EXP);
  const delta = rWad - BigInt(idx) * H_EXP;
  const anchor = EXP_ANCHOR[idx];
  return (anchor * (2n * WAD + delta)) / (2n * WAD - delta);
}

function isqrt16(x) {
  let r = 16n;
  while ((r + 1n) * (r + 1n) <= x) r += 1n;
  return r;
}

function gnorm16(u) {
  const S = isqrt16(u);
  const Ssq = S * S;
  const anchor = INV_SQRT_ANCHOR[Number(S - 16n)];
  return (anchor * (3n * Ssq + u)) / (3n * u + Ssq);
}

const xVec = [12n, 18n, 24n, 26n]; // sumSq = 144 + 324 + 576 + 676 = 1720 -> u = 430 in [256, 1024)
const sumSq = xVec.reduce((acc, v) => acc + v * v, 0n);
const u = sumSq / 4n;
const remMean = sumSq % 4n;
assert(u >= 256n && u < 1024n);
assert.strictEqual(u * 4n + remMean, sumSq);
const invRmsWad = gnorm16(u);
const exactInvRms = 1 / Math.sqrt(Number(u));
const invRmsRelErr = (Math.abs(Number(invRmsWad) / 1e18 - exactInvRms) / exactInvRms) * 100;
assert(invRmsRelErr < 0.006);

const logits = [100000000000000000n, 250000000000000000n, 400000000000000000n, 650000000000000000n];
const exps = logits.map(gexp16);
const sumExp = exps.reduce((a, b) => a + b, 0n);
assert(sumExp < (1n << 64n));
const probs = exps.map(e => (e * WAD) / sumExp);
const probSum = probs.reduce((a, b) => a + b, 0n);
assert(probSum >= WAD - 4n && probSum <= WAD);

console.log(
  `PASS [ZK-ML RMSNorm+Softmax]: N=4 combined layer verified. ` +
  `RMSNorm invSqrt rel err=${invRmsRelErr.toFixed(6)}%, Softmax probSum=${probSum} (1e18 WAD)`
);
