// SPDX-License-Identifier: MIT
pragma solidity ^0.8.20;

import "./GlogZK.sol";

/**
 * @title GexpZK & GpowZK
 * @author Udaybhansinh Rathod (ORCID: 0009-0005-5042-4586)
 * @notice O(1)-gas pure-rational exp(x) and x^y in 1e18 WAD fixed-point,
 *         derived from GPS sub-chamber Pade-[1/1] geometry.
 */
library GexpZK {
    uint256 internal constant WAD = 1e18;
    uint256 internal constant LN2_WAD = 693147180559945309;
    uint256 internal constant H_WAD   = 43321698784996581; // floor(ln(2)*1e18 / 16)

    function expAnchor16(uint256 idx) internal pure returns (uint256) {
        if (idx == 0)  return 1000000000000000000;
        if (idx == 1)  return 1044273782427413840;
        if (idx == 2)  return 1090507732665257659;
        if (idx == 3)  return 1138788634756691653;
        if (idx == 4)  return 1189207115002721067;
        if (idx == 5)  return 1241857812073484048;
        if (idx == 6)  return 1296839554651009666;
        if (idx == 7)  return 1354255546936892728;
        if (idx == 8)  return 1414213562373095049;
        if (idx == 9)  return 1476826145939499311;
        if (idx == 10) return 1542210825407940824;
        if (idx == 11) return 1610490331949254308;
        if (idx == 12) return 1681792830507429086;
        if (idx == 13) return 1756252160373299484;
        if (idx == 14) return 1834008086409342463;
        return 1915206561397147292;
    }

    /// @notice O(1) pure-rational exp(xWad) in 1e18 WAD for xWad in [0, 128 * WAD].
    function gexpWad(uint256 xWad) internal pure returns (uint256) {
        if (xWad == 0) return WAD;
        uint256 k = xWad / LN2_WAD;
        uint256 r = xWad % LN2_WAD;
        uint256 idx = r / H_WAD;
        if (idx > 15) idx = 15;
        uint256 delta = r - idx * H_WAD;

        uint256 anchor = expAnchor16(idx);
        uint256 num = anchor * (2 * WAD + delta);
        uint256 den = 2 * WAD - delta;
        uint256 baseExp = (num + (den >> 1)) / den;
        return baseExp << k;
    }

    /// @notice O(1) rational power x^yWad in 1e18 WAD (for integer x >= 1, yWad >= 0).
    function gpowWad(uint256 x, uint256 yWad) internal pure returns (uint256) {
        if (yWad == 0) return WAD;
        if (x == 1) return WAD;
        uint256 lnx = GlogZK.glogWad(x);
        uint256 prod = (lnx * yWad) / WAD;
        return gexpWad(prod);
    }
}
