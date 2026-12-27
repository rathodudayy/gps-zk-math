// SPDX-License-Identifier: MIT
pragma solidity ^0.8.20;

/**
 * @title GtrigZK
 * @author Udaybhansinh Rathod (ORCID: 0009-0005-5042-4586)
 * @notice O(1)-gas pure-rational sin(theta) and cos(theta) in 1e18 WAD fixed-point,
 *         derived from GPS 16-sub-chamber geometry + tangent half-angle Pade-[1/1] / Pade-[2/2].
 */
library GtrigZK {
    uint256 internal constant WAD = 1e18;
    uint256 internal constant PI_OVER_2_WAD = 1570796326794896619;
    uint256 internal constant PI_WAD        = 3141592653589793238;
    uint256 internal constant TWO_PI_WAD    = 6283185307179586477;
    uint256 internal constant H_WAD         = 98174770424681038; // floor(pi/2 * 1e18 / 16)

    function sinAnchor16(uint256 idx) internal pure returns (uint256) {
        if (idx == 0)  return 0;
        if (idx == 1)  return 98017140329560608;
        if (idx == 2)  return 195090322016128256;
        if (idx == 3)  return 290284677254462400;
        if (idx == 4)  return 382683432365089792;
        if (idx == 5)  return 471396736825997632;
        if (idx == 6)  return 555570233019602304;
        if (idx == 7)  return 634393284163645440;
        if (idx == 8)  return 707106781186547456;
        if (idx == 9)  return 773010453362737024;
        if (idx == 10) return 831469612302545280;
        if (idx == 11) return 881921264348355072;
        if (idx == 12) return 923879532511286912;
        if (idx == 13) return 956940335732208896;
        if (idx == 14) return 980785280403230464;
        return 995184726672196992;
    }

    function cosAnchor16(uint256 idx) internal pure returns (uint256) {
        if (idx == 0)  return 1000000000000000000;
        if (idx == 1)  return 995184726672196992;
        if (idx == 2)  return 980785280403230464;
        if (idx == 3)  return 956940335732208768;
        if (idx == 4)  return 923879532511286784;
        if (idx == 5)  return 881921264348355072;
        if (idx == 6)  return 831469612302545280;
        if (idx == 7)  return 773010453362737024;
        if (idx == 8)  return 707106781186547584;
        if (idx == 9)  return 634393284163645440;
        if (idx == 10) return 555570233019602304;
        if (idx == 11) return 471396736825997568;
        if (idx == 12) return 382683432365089600;
        if (idx == 13) return 290284677254462336;
        if (idx == 14) return 195090322016128320;
        return 98017140329560544;
    }

    /// @notice O(1) Pade-[1/1] tangent half-angle (t = delta / 2) for thetaWad in [0, PI_OVER_2_WAD).
    function gtrigPade11(uint256 thetaWad) internal pure returns (uint256 sinWad, uint256 cosWad) {
        require(thetaWad < PI_OVER_2_WAD, "theta out of [0, pi/2)");
        uint256 idx = thetaWad / H_WAD;
        if (idx > 15) idx = 15;
        uint256 d = thetaWad - idx * H_WAD;

        uint256 s0 = sinAnchor16(idx);
        uint256 c0 = cosAnchor16(idx);

        uint256 w2 = WAD * WAD;
        uint256 d2 = d * d;
        uint256 den = 4 * w2 + d2;
        uint256 cDelta = 4 * w2 - d2;
        uint256 sDelta = 4 * WAD * d;

        sinWad = (s0 * cDelta + c0 * sDelta) / den;
        cosWad = (c0 * cDelta - s0 * sDelta) / den;
    }

    /// @notice O(1) Pade-[2/2] tangent half-angle (t = 6*delta / (12 - delta^2)) for thetaWad in [0, PI_OVER_2_WAD).
    function gtrigPade22(uint256 thetaWad) internal pure returns (uint256 sinWad, uint256 cosWad) {
        require(thetaWad < PI_OVER_2_WAD, "theta out of [0, pi/2)");
        uint256 idx = thetaWad / H_WAD;
        if (idx > 15) idx = 15;
        uint256 d = thetaWad - idx * H_WAD;

        uint256 s0 = sinAnchor16(idx);
        uint256 c0 = cosAnchor16(idx);

        uint256 d2 = (d * d) / WAD;
        uint256 d4 = (d2 * d2) / WAD;
        uint256 den = 144 * WAD + 12 * d2 + d4;
        uint256 cDelta = 144 * WAD - 60 * d2 + d4;
        uint256 sDelta = (d * (144 * WAD - 12 * d2)) / WAD;

        sinWad = (s0 * cDelta + c0 * sDelta) / den;
        cosWad = (c0 * cDelta - s0 * sDelta) / den;
    }

    /// @notice Full-circle [0, 2*pi) quadrant-reduced sin & cos in signed 1e18 WAD using Pade-[2/2].
    function gsinCosWad(uint256 thetaWad) internal pure returns (int256 sinWad, int256 cosWad) {
        uint256 t = thetaWad % TWO_PI_WAD;
        if (t < PI_OVER_2_WAD) {
            (uint256 s, uint256 c) = gtrigPade22(t);
            return (int256(s), int256(c));
        } else if (t < PI_WAD) {
            uint256 r = PI_WAD - t;
            if (r >= PI_OVER_2_WAD) return (int256(WAD), 0);
            (uint256 s, uint256 c) = gtrigPade22(r);
            return (int256(s), -int256(c));
        } else if (t < PI_WAD + PI_OVER_2_WAD) {
            (uint256 s, uint256 c) = gtrigPade22(t - PI_WAD);
            return (-int256(s), -int256(c));
        } else {
            uint256 r = TWO_PI_WAD - t;
            if (r >= PI_OVER_2_WAD) return (-int256(WAD), 0);
            (uint256 s, uint256 c) = gtrigPade22(r);
            return (-int256(s), int256(c));
        }
    }
}
