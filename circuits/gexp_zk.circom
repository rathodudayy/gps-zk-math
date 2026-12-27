pragma circom 2.1.6;

/*
 * GexpZK Sub-Chamber Pade-[1/1] Exponential Template (Circom 2.1)
 * Author: Udaybhansinh Rathod (ORCID: 0009-0005-5042-4586)
 *
 * Computes exp(r) in 1e18 WAD fixed-point for r in [0, ln(2)*WAD) using:
 *   - 16 equal sub-chambers of width h = floor(ln(2)*WAD / 16) = 43321698784996581
 *   - 4x4 bilinear anchor lookup (5 non-linear gates) for E(idx) = round(exp(idx * h) * 1e18)
 *   - Single-division Pade-[1/1] factor: q * (2*WAD - delta) + e = E(idx) * (2*WAD + delta)
 *
 * Cubic error bound: delta^3 / 12 < 6.8e-6 (< 0.0007% relative error).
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

template GexpZK16() {
    signal input r;       // Fixed-point input in [0, 693147180559945309) (1e18 WAD)
    signal output expWad; // Pure-rational exp(r) * 1e18

    var WAD = 1000000000000000000;
    var H   = 43321698784996581; // floor(ln(2) * 1e18 / 16)

    // 16 exact precomputed anchors round(exp(i * ln(2)/16) * 1e18), i = 0..15
    var ANCHOR[16] = [
        1000000000000000000, 1044273782427413840, 1090507732665257659, 1138788634756691653,
        1189207115002721067, 1241857812073484048, 1296839554651009666, 1354255546936892728,
        1414213562373095049, 1476826145939499311, 1542210825407940824, 1610490331949254308,
        1681792830507429086, 1756252160373299484, 1834008086409342463, 1915206561397147292
    ];

    // 1. Decompose r = idx * H + delta, idx in [0..15], delta in [0..H]
    signal idx;
    signal delta;
    idx <-- r \ H;
    delta <-- r % H;
    r === idx * H + delta;

    component idxBits = Num2BitsStrict(4);
    idxBits.in <== idx;

    // Range-check 0 <= delta < 2^56 (H < 2^56)
    component deltaBits = Num2BitsStrict(56);
    deltaBits.in <== delta;

    // 2. Bilinear 4x4 Anchor Lookup (5 non-linear gates)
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

    // 3. Single-Division Pade-[1/1] Factor: q * (2*WAD - delta) + e = anchor * (2*WAD + delta)
    signal num <== anchor * (2 * WAD + delta);
    signal den <== 2 * WAD - delta;
    signal q;
    signal e;
    q <-- num \ den;
    e <-- num % den;
    q * den === num - e;

    // Prove 0 <= e < den (den < 2*WAD < 2^61)
    component eBits = Num2BitsStrict(61);
    eBits.in <== e;

    component eLtDen = Num2BitsStrict(61);
    eLtDen.in <== den - 1 - e;

    expWad <== q;
}

component main {public [r]} = GexpZK16();
