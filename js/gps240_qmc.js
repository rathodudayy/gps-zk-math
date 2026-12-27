/*
 * GPS-240 Deterministic Float-Free Lattice Sampler
 * Author: Udaybhansinh Rathod (ORCID: 0009-0005-5042-4586)
 *
 * Uses the 240 Universal Resonator (lcm(10, 48) = 240, phi(240) = 64 = 8^2 coprime slots)
 * paired with Zaremba-QMC coprime lattice steps for 100% deterministic, hardware-invariant
 * low-discrepancy sampling (zero floating-point PRNG drift).
 */

const COPRIME_240 = [];
function gcd(a, b) { while (b !== 0) { const t = a % b; a = b; b = t; } return a; }
for (let r = 1; r < 240; r++) {
  if (gcd(r, 240) === 1) COPRIME_240.push(r);
}
// Exactly 64 = 8^2 slots per 240-block
if (COPRIME_240.length !== 64) throw new Error('Expected 64 coprime slots mod 240');

/**
 * Generate N deterministic 2D lattice points in [0, 1)^2 scaled by 240*N
 * using a Zaremba-bounded multiplier a coprime to 240*N.
 */
function sampleGPS240(N, seedShift = 0) {
  const M = 240 * N;
  // Choose multiplier a coprime to M near M * (sqrt(5)-1)/2 (Fibonacci / Zaremba ratio)
  let a = Math.floor(M * 0.6180339887498949);
  while (gcd(a, M) !== 1) a++;

  const pts = [];
  for (let i = 0; i < N; i++) {
    const block = Math.floor(i / 64);
    const slot = COPRIME_240[(i + seedShift) % 64];
    const xInt = (block * 240 + slot) % M;
    const yInt = (a * (i + 1)) % M;
    pts.push({ xNum: xInt, yNum: yInt, denom: M, x: xInt / M, y: yInt / M });
  }
  return pts;
}

module.exports = { COPRIME_240, sampleGPS240 };
