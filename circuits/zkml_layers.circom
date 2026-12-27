pragma circom 2.1.6;

/*
 * ZK-ML Combined Softmax + RMSNorm Layer Templates (Circom 2.1)
 * Author: Udaybhansinh Rathod (ORCID: 0009-0005-5042-4586)
 *
 * Combines:
 *   - GexpZK16 (16-sub-chamber Pade-[1/1] exponential) -> SoftmaxZK(N)
 *   - GnormZKChamber16 (quadratic-chamber Pade-[1/1] 1/sqrt(u)) -> RMSNormZK(N)
 *   - ZKML_RMSNormSoftmax(N) combining both layers in a single ZK-ML circuit.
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

    var ANCHOR[16] = [
        1000000000000000000, 1044273782427413840, 1090507732665257659, 1138788634756691653,
        1189207115002721067, 1241857812073484048, 1296839554651009666, 1354255546936892728,
        1414213562373095049, 1476826145939499311, 1542210825407940824, 1610490331949254308,
        1681792830507429086, 1756252160373299484, 1834008086409342463, 1915206561397147292
    ];

    signal idx;
    signal delta;
    idx <-- r \ H;
    delta <-- r % H;
    r === idx * H + delta;

    component idxBits = Num2BitsStrict(4);
    idxBits.in <== idx;

    component deltaBits = Num2BitsStrict(56);
    deltaBits.in <== delta;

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

    signal num <== anchor * (2 * WAD + delta);
    signal den <== 2 * WAD - delta;
    signal q;
    signal e;
    q <-- num \ den;
    e <-- num % den;
    q * den === num - e;

    component eBits = Num2BitsStrict(61);
    eBits.in <== e;

    component eLtDen = Num2BitsStrict(61);
    eLtDen.in <== den - 1 - e;

    expWad <== q;
}

function isqrt_witness(x) {
    var r = 16;
    while ((r + 1) * (r + 1) <= x) {
        r += 1;
    }
    return r;
}

template GnormZKChamber16() {
    signal input u;           // Normalized integer in [256, 1024)
    signal output invSqrtWad; // Pure-rational (1/sqrt(u)) * 1e18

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

    signal num <== anchor * (3 * S_sq + u);
    signal den <== 3 * u + S_sq;
    signal q;
    signal e;
    q <-- num \ den;
    e <-- num % den;
    q * den === num - e;

    component eRange = Num2BitsStrict(12);
    eRange.in <== e;
    component eLtDen = Num2BitsStrict(12);
    eLtDen.in <== den - 1 - e;

    invSqrtWad <== q;
}

template SoftmaxZK(N) {
    signal input r[N];      // Reduced logits in [0, ln(2)*WAD) (1e18 WAD)
    signal output probs[N]; // Softmax probabilities in 1e18 WAD

    var WAD = 1000000000000000000;

    component expComp[N];
    var sumAcc = 0;
    for (var i = 0; i < N; i++) {
        expComp[i] = GexpZK16();
        expComp[i].r <== r[i];
        sumAcc += expComp[i].expWad;
    }
    signal sumExp <== sumAcc;

    signal rem[N];
    component remRange[N];
    component remLtSum[N];

    for (var i = 0; i < N; i++) {
        signal num <== expComp[i].expWad * WAD;
        probs[i] <-- num \ sumExp;
        rem[i] <-- num % sumExp;
        probs[i] * sumExp === num - rem[i];

        // Prove 0 <= rem[i] < sumExp (for N <= 8, sumExp < 16*WAD < 2^64)
        remRange[i] = Num2BitsStrict(64);
        remRange[i].in <== rem[i];
        remLtSum[i] = Num2BitsStrict(64);
        remLtSum[i].in <== sumExp - 1 - rem[i];
    }
}

template RMSNormZK(N) {
    signal input x[N];     // Activation vector (mean(x^2) in [256, 1024))
    signal output y[N];    // RMS-normalized output x[i] * invRmsWad (1e18 WAD)
    signal output invRmsWad;

    signal xSq[N];
    var sumSqAcc = 0;
    for (var i = 0; i < N; i++) {
        xSq[i] <== x[i] * x[i];
        sumSqAcc += xSq[i];
    }
    signal sumSq <== sumSqAcc;

    signal u;
    signal remMean;
    u <-- sumSq \ N;
    remMean <-- sumSq % N;
    u * N === sumSq - remMean;

    component remRange = Num2BitsStrict(8);
    remRange.in <== remMean;
    component remLtN = Num2BitsStrict(8);
    remLtN.in <== N - 1 - remMean;

    component gnorm = GnormZKChamber16();
    gnorm.u <== u;
    invRmsWad <== gnorm.invSqrtWad;

    for (var i = 0; i < N; i++) {
        y[i] <== x[i] * invRmsWad;
    }
}

template ZKML_RMSNormSoftmax(N) {
    signal input x[N];      // Activations for RMSNorm (mean(x^2) in [256, 1024))
    signal input logits[N]; // Reduced logits for Softmax in [0, ln(2)*WAD)
    signal output normY[N]; // RMSNorm output (1e18 WAD)
    signal output probs[N]; // Softmax output (1e18 WAD)

    component rms = RMSNormZK(N);
    component sm = SoftmaxZK(N);

    for (var i = 0; i < N; i++) {
        rms.x[i] <== x[i];
        sm.r[i] <== logits[i];
    }

    for (var i = 0; i < N; i++) {
        normY[i] <== rms.y[i];
        probs[i] <== sm.probs[i];
    }
}

component main {public [x, logits]} = ZKML_RMSNormSoftmax(4);
