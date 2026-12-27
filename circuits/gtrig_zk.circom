pragma circom 2.1.6;

/*
 * GtrigZK Sub-Chamber Pade-[1/1] & Pade-[2/2] Trigonometric Templates (Circom 2.1)
 * Author: Udaybhansinh Rathod (ORCID: 0009-0005-5042-4586)
 *
 * Computes sin(theta) and cos(theta) in 1e18 WAD fixed-point for theta in [0, pi/2 * WAD) using:
 *   - 16 equal sub-chambers of width H = floor((pi/2 * WAD) / 16) = 98174770424681038
 *   - Shared 4x4 bilinear anchor lookup (8 non-linear gates total) for:
 *       SIN_ANCHOR[idx] = round(sin(idx * H / WAD) * 1e18)
 *       COS_ANCHOR[idx] = round(cos(idx * H / WAD) * 1e18)
 *   - Tangent half-angle rational step for delta = theta - idx * H:
 *       1) GtrigZK16_Pade11: t = delta / 2
 *            sin(delta) ~= 4*delta / (4 + delta^2),  cos(delta) ~= (4 - delta^2) / (4 + delta^2)
 *            Cubic error bound: delta^3 / 12 < 7.9e-5
 *       2) GtrigZK16_Pade22: t = 6*delta / (12 - delta^2)
 *            sin(delta) ~= delta*(144 - 12*delta^2) / (144 + 12*delta^2 + delta^4)
 *            cos(delta) ~= (144 - 60*delta^2 + delta^4) / (144 + 12*delta^2 + delta^4)
 *            Quintic error bound: delta^5 / 720 < 1.3e-8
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

template GtrigBilinearAnchors16() {
    signal input idx;
    signal output sin0;
    signal output cos0;

    var SIN_ANCHOR[16] = [
        0, 98017140329560608, 195090322016128256, 290284677254462400,
        382683432365089792, 471396736825997632, 555570233019602304, 634393284163645440,
        707106781186547456, 773010453362737024, 831469612302545280, 881921264348355072,
        923879532511286912, 956940335732208896, 980785280403230464, 995184726672196992
    ];

    var COS_ANCHOR[16] = [
        1000000000000000000, 995184726672196992, 980785280403230464, 956940335732208768,
        923879532511286784,  881921264348355072, 831469612302545280, 773010453362737024,
        707106781186547584,  634393284163645440, 555570233019602304, 471396736825997568,
        382683432365089600,  290284677254462336, 195090322016128320, 98017140329560544
    ];

    component idxBits = Num2BitsStrict(4);
    idxBits.in <== idx;

    // Shared 4x4 bilinear products (2 non-linear gates)
    signal p01 <== idxBits.out[0] * idxBits.out[1];
    signal p23 <== idxBits.out[2] * idxBits.out[3];

    // Sin anchor lookup (3 non-linear gates)
    var LS[4];
    for (var i = 0; i < 4; i++) {
        var s0 = SIN_ANCHOR[i];
        var s1 = SIN_ANCHOR[i + 4];
        var s2 = SIN_ANCHOR[i + 8];
        var s3 = SIN_ANCHOR[i + 12];
        LS[i] = s0 + (s1 - s0) * idxBits.out[2] + (s2 - s0) * idxBits.out[3] + (s0 - s1 - s2 + s3) * p23;
    }
    signal ts1 <== (idxBits.out[0] - p01) * (LS[1] - LS[0]);
    signal ts2 <== (idxBits.out[1] - p01) * (LS[2] - LS[0]);
    signal ts3 <== p01 * (LS[3] - LS[0]);
    sin0 <== LS[0] + ts1 + ts2 + ts3;

    // Cos anchor lookup (3 non-linear gates)
    var LC[4];
    for (var i = 0; i < 4; i++) {
        var c0 = COS_ANCHOR[i];
        var c1 = COS_ANCHOR[i + 4];
        var c2 = COS_ANCHOR[i + 8];
        var c3 = COS_ANCHOR[i + 12];
        LC[i] = c0 + (c1 - c0) * idxBits.out[2] + (c2 - c0) * idxBits.out[3] + (c0 - c1 - c2 + c3) * p23;
    }
    signal tc1 <== (idxBits.out[0] - p01) * (LC[1] - LC[0]);
    signal tc2 <== (idxBits.out[1] - p01) * (LC[2] - LC[0]);
    signal tc3 <== p01 * (LC[3] - LC[0]);
    cos0 <== LC[0] + tc1 + tc2 + tc3;
}

template GtrigZK16_Pade11() {
    signal input theta;   // Fixed-point angle in [0, 1570796326794896619) (1e18 WAD)
    signal output sinWad; // Pure-rational sin(theta) * 1e18
    signal output cosWad; // Pure-rational cos(theta) * 1e18

    var WAD = 1000000000000000000;
    var H   = 98174770424681038; // floor(pi/2 * 1e18 / 16)

    // 1. Decompose theta = idx * H + delta, idx in [0..15], delta < 2^57
    signal idx;
    signal delta;
    idx <-- (theta \ H) > 15 ? 15 : (theta \ H);
    delta <-- theta - idx * H;
    theta === idx * H + delta;

    component deltaBits = Num2BitsStrict(57);
    deltaBits.in <== delta;

    // 2. Shared 4x4 bilinear anchor lookup
    component anchors = GtrigBilinearAnchors16();
    anchors.idx <== idx;

    // 3. Tangent half-angle Pade-[1/1] step (t = delta / 2)
    signal d2 <== delta * delta;
    signal den <== 4 * WAD * WAD + d2;
    signal cDelta <== 4 * WAD * WAD - d2;
    signal sDelta <== 4 * WAD * delta;

    signal sinTerm1 <== anchors.sin0 * cDelta;
    signal sinTerm2 <== anchors.cos0 * sDelta;
    signal sinNum <== sinTerm1 + sinTerm2;

    signal cosTerm1 <== anchors.cos0 * cDelta;
    signal cosTerm2 <== anchors.sin0 * sDelta;
    signal cosNum <== cosTerm1 - cosTerm2;

    signal qSin;
    signal eSin;
    qSin <-- sinNum \ den;
    eSin <-- sinNum % den;
    qSin * den === sinNum - eSin;

    signal qCos;
    signal eCos;
    qCos <-- cosNum \ den;
    eCos <-- cosNum % den;
    qCos * den === cosNum - eCos;

    // Prove 0 <= eSin, eCos < den (den < 4.01e36 < 2^122)
    component eSinRange = Num2BitsStrict(122);
    eSinRange.in <== eSin;
    component eSinLtDen = Num2BitsStrict(122);
    eSinLtDen.in <== den - 1 - eSin;

    component eCosRange = Num2BitsStrict(122);
    eCosRange.in <== eCos;
    component eCosLtDen = Num2BitsStrict(122);
    eCosLtDen.in <== den - 1 - eCos;

    sinWad <== qSin;
    cosWad <== qCos;
}

template GtrigZK16_Pade22() {
    signal input theta;   // Fixed-point angle in [0, 1570796326794896619) (1e18 WAD)
    signal output sinWad; // Pure-rational sin(theta) * 1e18
    signal output cosWad; // Pure-rational cos(theta) * 1e18

    var WAD = 1000000000000000000;
    var H   = 98174770424681038; // floor(pi/2 * 1e18 / 16)

    // 1. Decompose theta = idx * H + delta, idx in [0..15], delta < 2^57
    signal idx;
    signal delta;
    idx <-- (theta \ H) > 15 ? 15 : (theta \ H);
    delta <-- theta - idx * H;
    theta === idx * H + delta;

    component deltaBits = Num2BitsStrict(57);
    deltaBits.in <== delta;

    // 2. Shared 4x4 bilinear anchor lookup
    component anchors = GtrigBilinearAnchors16();
    anchors.idx <== idx;

    // 3. Tangent half-angle Pade-[2/2] step (t = 6*delta / (12 - delta^2))
    signal d2_raw <== delta * delta;
    signal d2;
    signal e_d2;
    d2 <-- d2_raw \ WAD;
    e_d2 <-- d2_raw % WAD;
    d2 * WAD === d2_raw - e_d2;
    component ed2Range = Num2BitsStrict(60);
    ed2Range.in <== e_d2;
    component ed2LtWad = Num2BitsStrict(60);
    ed2LtWad.in <== WAD - 1 - e_d2;

    signal d4_raw <== d2 * d2;
    signal d4;
    signal e_d4;
    d4 <-- d4_raw \ WAD;
    e_d4 <-- d4_raw % WAD;
    d4 * WAD === d4_raw - e_d4;
    component ed4Range = Num2BitsStrict(60);
    ed4Range.in <== e_d4;
    component ed4LtWad = Num2BitsStrict(60);
    ed4LtWad.in <== WAD - 1 - e_d4;

    signal sDelta_raw <== delta * (144 * WAD - 12 * d2);
    signal sDelta;
    signal e_sDelta;
    sDelta <-- sDelta_raw \ WAD;
    e_sDelta <-- sDelta_raw % WAD;
    sDelta * WAD === sDelta_raw - e_sDelta;
    component esRange = Num2BitsStrict(60);
    esRange.in <== e_sDelta;
    component esLtWad = Num2BitsStrict(60);
    esLtWad.in <== WAD - 1 - e_sDelta;

    signal cDelta <== 144 * WAD - 60 * d2 + d4;
    signal den <== 144 * WAD + 12 * d2 + d4;

    signal sinTerm1 <== anchors.sin0 * cDelta;
    signal sinTerm2 <== anchors.cos0 * sDelta;
    signal sinNum <== sinTerm1 + sinTerm2;

    signal cosTerm1 <== anchors.cos0 * cDelta;
    signal cosTerm2 <== anchors.sin0 * sDelta;
    signal cosNum <== cosTerm1 - cosTerm2;

    signal qSin;
    signal eSin;
    qSin <-- sinNum \ den;
    eSin <-- sinNum % den;
    qSin * den === sinNum - eSin;

    signal qCos;
    signal eCos;
    qCos <-- cosNum \ den;
    eCos <-- cosNum % den;
    qCos * den === cosNum - eCos;

    // Prove 0 <= eSin, eCos < den (den < 1.45e20 < 2^68)
    component eSinRange = Num2BitsStrict(68);
    eSinRange.in <== eSin;
    component eSinLtDen = Num2BitsStrict(68);
    eSinLtDen.in <== den - 1 - eSin;

    component eCosRange = Num2BitsStrict(68);
    eCosRange.in <== eCos;
    component eCosLtDen = Num2BitsStrict(68);
    eCosLtDen.in <== den - 1 - eCos;

    sinWad <== qSin;
    cosWad <== qCos;
}

component main {public [theta]} = GtrigZK16_Pade22();
