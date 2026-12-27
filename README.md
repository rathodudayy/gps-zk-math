# GPS-ZK Math Suite — Float-Free `ln`, `exp`, `1/sqrt`, `x^y` & Deterministic QMC for ZK-ML and Solidity

**Complete pure-rational, float-free non-linear math suite (`ln`, `exp`, `1/sqrt`, `x^y`, `softmax`, `RMSNorm`, Shannon entropy, and deterministic QMC) derived from Geometric Prime Square (GPS) quadratic-chamber geometry.**

[![Release v1.0.0](https://img.shields.io/badge/release-v1.0.0-blue)](https://github.com/rathodudayy/gps-zk-math/releases/tag/v1.0.0)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![ORCID](https://img.shields.io/badge/ORCID-0009--0005--5042--4586-brightgreen)](https://orcid.org/0009-0005-5042-4586)

**Author:** Udaybhansinh Rathod  
**Foundation:** Geometric Prime Square (GPS) Trilogy — [Paper I](https://doi.org/10.5281/zenodo.25553144) · [Paper II](https://doi.org/10.5281/zenodo.25553326) · [Paper III](https://doi.org/10.5281/zenodo.25556585)

---

## Verified Primitives in This Suite

| Primitive | Target Operation | Implementation | Verified Accuracy (`test/verify_all.js`) |
| --- | --- | --- | --- |
| **`Glog-ZK`** | Natural log $\ln(x)$ & Shannon entropy | [`circuits/glog_zk.circom`](circuits/glog_zk.circom) · [`contracts/GlogZK.sol`](contracts/GlogZK.sol) | **50 R1CS** · `768/768` `[256, 1023]` · max rel err **`0.002401%`** |
| **`Gexp-ZK`** | Exponential $e^r$ ($r \in [0, \ln 2)$) & `softmax` | [`circuits/gexp_zk.circom`](circuits/gexp_zk.circom) · [`contracts/GexpZK.sol`](contracts/GexpZK.sol) | `1,600/1,600` points · max rel err **`0.000658%`** |
| **`Gnorm-ZK`** | Inverse square root $1/\sqrt{u}$ (`RMSNorm` / cosine) | [`circuits/gnorm_zk.circom`](circuits/gnorm_zk.circom) | `768/768` `[256, 1023]` · max rel err **`0.005102%`** |
| **`Gpow-ZK`** | Arbitrary rational powers $x^y$ (weighted AMMs) | [`contracts/GexpZK.sol`](contracts/GexpZK.sol) (`gpowWad`) | `300^0.5 = 17.320538` (**`0.000171%`** rel err) |
| **`Gtrig-ZK`** | $\sin(\theta), \cos(\theta)$ ($\theta \in [0, \pi/2)$) | [`circuits/gtrig_zk.circom`](circuits/gtrig_zk.circom) · [`contracts/GtrigZK.sol`](contracts/GtrigZK.sol) | `1,600/1,600` pts · Padé-[1/1]: `7.640e-5` abs err · Padé-[2/2]: **`1.204e-8`** abs err (`4.441e-16` unit-circle err) |
| **`ZKML-Layers`** | Combined `RMSNormZK` + `SoftmaxZK` block | [`circuits/zkml_layers.circom`](circuits/zkml_layers.circom) | `N=4` verified · `RMSNorm` `0.001182%` rel err · `Softmax` sum `999999999999999998` WAD |
| **`GPS-240`** | Hardware-invariant deterministic QMC sampler | [`js/gps240_qmc.js`](js/gps240_qmc.js) | $\varphi(240) = 64 = 8^2$ slots · `256/256` unique points |

---

## Why Quadratic Chambers + Padé-[1/1] Beat High-Degree Polynomials

1. **`Glog-ZK` ($\ln u$):** In chamber $S = \lfloor \sqrt{u} \rfloor \in [16, 31]$, $\ln(1 + \delta) \approx \frac{2\delta}{2 + \delta}$ with error $\le \delta^3/12 < 0.002401\%$.
2. **`Gexp-ZK` ($e^r$):** Splits $[0, \ln 2)$ into 16 sub-chambers ($h = \ln 2 / 16$) using the same 5-gate $4 \times 4$ bilinear anchor lookup + $e^\delta \approx \frac{2+\delta}{2-\delta}$, giving `< 0.000658%` error.
3. **`Gnorm-ZK` ($1/\sqrt{u}$):** Uses $(1 + \delta)^{-1/2} \approx \frac{4 + \delta}{4 + 3\delta} = \frac{3S^2 + u}{3u + S^2}$, matching Taylor terms through $O(\delta^2)$ identically with residual $\delta^3/32$ (`0.005102%` max error).
4. **`Gpow-ZK` ($x^y$):** Composes `GlogZK.glogWad(x)` and `GexpZK.gexpWad` in $O(1)$ Solidity gas.
5. **`Gtrig-ZK` ($\sin\theta, \cos\theta$):** Splits $[0, \pi/2)$ into 16 sub-chambers ($h = \pi / 32$) with a shared 8-gate $4 \times 4$ bilinear lookup for $(\sin_0, \cos_0)$ and tangent half-angle rational steps ($t = \delta/2$ for Padé-[1/1], $t = \frac{6\delta}{12 - \delta^2}$ for Padé-[2/2]), preserving $\sin^2\theta + \cos^2\theta = 1$ identically (`4.441e-16` max float64 residual).
6. **`ZKML-Layers` (`RMSNormZK` + `SoftmaxZK`):** Composes `GnormZKChamber16` and `GexpZK16` in a single Circom 2.1 circuit with exact division-remainder range checks.
7. **`GPS-240`:** Uses $\varphi(240) = 64 = 8^2$ coprime slots with Zaremba-bounded multipliers for deterministic, float-free low-discrepancy sampling.

---

## Quick Verification

```bash
node test/verify_all.js
node test/verify_gtrig_zk.js
```
