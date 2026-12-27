pragma circom 2.1.6;

/*
 * GnormZK Chamber Pade-[1/1] Inverse Square Root Template (Circom 2.1)
 * Author: Udaybhansinh Rathod (ORCID: 0009-0005-5042-4586)
 *
 * Computes 1 / sqrt(u) in 1e18 WAD fixed-point for u in [256, 1024) using:
 *   - Quadratic chamber check: S^2 <= u < (S + 1)^2, S in [16..31]
 *   - 4x4 bilinear anchor lookup (5 non-linear gates) for R(S) = round(1e18 / S)
 *   - Single-division Pade-[1/1] chamber factor:
 *       (1 + delta)^(-1/2) ~= (4 + delta) / (4 + 3*delta) = (3*S^2 + u) / (3*u + S^2)
 *     matching Taylor terms through O(delta^2) with residual delta^3 / 32 < 6.1e-5.
 */

template Num2BitsStrict(n) {
    signal input in;
    signal output out[n];
    var lc = 0;
    var e2 = 1;
    for (var i = 0; i < n; i++) {
        out[i] <-- (in >> i) & 1;
        out[i] * (1 - out[i]) === 0;
        lc += out[i] * e2;
        e2 = e2 + e2;
    }
    lc === in;
}

template GnormZKChamber16() {
    signal input u;          // Normalized integer in [256, 1024)
    signal output invSqrtWad; // Pure-rational (1/sqrt(u)) * 1e18

    // 16 exact precomputed anchors round(1e18 / S), S = 16..31
    var ANCHOR[16] = [
        62500000000000000, 58823529411764706, 55555555555555556, 52631578947368421,
        50000000000000000, 47619047619047619, 45454545454545455, 43478260869565217,
        41666666666666667, 40000000000000000, 38461538461538462, 37037037037037037,
        35714285714285714, 34482758620689655, 33333333333333333, 32258064516129032
    ];

    signal S;
    S <-- isqrt_witness(u);
    signal S_sq <== S * S;

    signal rem <== u - S_sq;
    component remRange = Num2BitsStrict(6);
    remRange.in <== rem;
    component gapRange = Num2BitsStrict(6);
    gapRange.in <== 2 * S - rem;

    component idxBits = Num2BitsStrict(4);
    idxBits.in <== S - 16;

    signal p01 <== idxBits.out[0] * idxBits.out[1];
    signal p23 <== idxBits.out[2] * idxBits.out[3];

    var L[4];
    for (var i = 0; i < 4; i++) {
        var a0 = ANCHOR[i];
        var a1 = ANCHOR[i + 4];
        var a2 = ANCHOR[i + 8];
        var a3 = ANCHOR[i + 12];
        L[i] = a0 + (a1 - a0) * idxBits.out[2] + (a2 - a0) * idxBits.out[3] + (a0 - a1 - a2 + a3) * p23;
    }

    signal t1 <== (idxBits.out[0] - p01) * (L[1] - L[0]);
    signal t2 <== (idxBits.out[1] - p01) * (L[2] - L[0]);
    signal t3 <== p01 * (L[3] - L[0]);
    signal anchor <== L[0] + t1 + t2 + t3;

    // Pade-[1/1] inverse sqrt: q * (3*u + S_sq) + e = anchor * (3*S_sq + u)
    signal num <== anchor * (3 * S_sq + u);
    signal den <== 3 * u + S_sq;
    signal q;
    signal e;
    q <-- num \ den;
    e <-- num % den;
    q * den === num - e;

    // 0 <= e < den (den <= 3*1023 + 961 = 4030 < 2^12)
    component eRange = Num2BitsStrict(12);
    eRange.in <== e;
    component eLtDen = Num2BitsStrict(12);
    eLtDen.in <== den - 1 - e;

    invSqrtWad <== q;
}

function isqrt_witness(x) {
    var r = 16;
    while ((r + 1) * (r + 1) <= x) {
        r += 1;
    }
    return r;
}

component main {public [u]} = GnormZKChamber16();
