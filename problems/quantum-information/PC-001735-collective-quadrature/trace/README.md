# Selected dated research and verification records

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

All times are UTC on 2026-12-29. This is a partial activity and artifact record. Development times are approximate. The full mathematical arguments and repeatable checks are in the linked files.

| Time | Event or artifact |
|---|---|
| 06:07–06:09 | Retrieved the [original problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1735), [review #6257](https://github.com/OpenRSI-Foundation/physics-commons/issues/6257), [verifier #1483](https://github.com/OpenRSI-Foundation/physics-commons/issues/1483) and feedback on [the earlier discrete construction](https://github.com/OpenRSI-Foundation/physics-commons/issues/10729). |
| 06:10–06:22 | Developed the distributed sum-coordinate code, noisy difference replacement, gain and Fourier readout. Included the preparation problem with mixed logical inputs. |
| 06:22–06:27 | Checked the literature on multimode codes, continuous-variable teleportation and bounds on oscillator codes. See the [source links](../README.md). |
| 06:29–06:36 | Wrote [channel estimates](../channels.md) and [gate estimates](../gates.md), including the variance correction for the nonlinear potential. |
| 06:46–06:51 | Specified neutral cycles between elementary rotations and bounded the physical shear coefficients. Added [finite-input synthesis, two-block initialization and threshold quantifiers](../compile.md). |
| 06:52–06:57 | Further search for single-quadrature thresholds. First CPU checks compared physical beam splitters with Walsh coordinates, tested calibration and included a gain schedule that violates the uniform bound. |
| 07:00–07:03 | Added [fixed physical frequency](../fixed.md). Reviewed the amplitude, prefix-moment and limiting arguments. Checked official records, all-state issue search and the solution template. Extended [the test script](../check.py) to the fixed-frequency case. |
| 07:03:53–07:04:10 | First run of the extended checks completed on a remote CPU with [this output](../checked.txt). |
| 07:07–07:10 | Reviewed prior multirail teleportation and added the polynomial convergence estimate for a fixed oscillator program. |
| 07:07:44–07:15:12 | Repeated the extended checks on a second remote CPU with Python 3.12.3 at low scheduling priority. The stdout comparison was byte-identical. |

OpenAI Codex assisted with research, development, writing and checks. A separate AI review examined the oscillator estimates and the fixed-frequency implementation. No external expert verification is implied.
