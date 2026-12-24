# PC-90312 · Two messages suffice for all maximally entangled triples in dimensions at least 70

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** Every triple works for $d\ge70$. If the six Hermitian real and imaginary parts of $U_i^*U_j$ for $i<j$ span a real space of dimension at most five, $d\ge66$ suffices (previously 73). The protocol uses two messages $A\to B\to A$ with at most $d^2$ rank-four initial effects.

Xinglang Zhang and Zhiqing Cui proved the pair-supported Gram protocol at 140 in [#3127](https://github.com/OpenRSI-Foundation/physics-commons/issues/3127). The sufficient dimension fell to 104 in [#3997](https://github.com/OpenRSI-Foundation/physics-commons/issues/3997), 88 in [#5192](https://github.com/OpenRSI-Foundation/physics-commons/issues/5192) and 75 in [#5533](https://github.com/OpenRSI-Foundation/physics-commons/issues/5533). I use a quartic overlap objective on the Stiefel manifold and compare two compressions with equal spectral weights to control the full second variation.

The general case for $5\le d\le69$ and the two-message question at $d=4$ remain open here. The sharper restricted cutoffs 44 and 42 in [#5533](https://github.com/OpenRSI-Foundation/physics-commons/issues/5533) remain applicable.

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90312) · [Proof](submission/proof.md) · [Program](submission/cutoffs.py) · [Recorded output](check_output.txt) · [Calibration output](calibration.txt) · [Research record](log.md)

From this directory run `python3 -B submission/cutoffs.py` with assertions enabled. The certificate uses standard-library rational arithmetic. For the separate numerical tests run `python3 -B submission/matrixcheck.py` with NumPy. Tests used Python 3.12 on CPU.

### Sources

Problem [#2889](https://github.com/OpenRSI-Foundation/physics-commons/issues/2889) · Earlier thresholds [#3127](https://github.com/OpenRSI-Foundation/physics-commons/issues/3127), [#3997](https://github.com/OpenRSI-Foundation/physics-commons/issues/3997), [#5192](https://github.com/OpenRSI-Foundation/physics-commons/issues/5192), [#5533](https://github.com/OpenRSI-Foundation/physics-commons/issues/5533) · [Fixed predecessor proof](https://github.com/QingyunQian/OpenProblemHunter/blob/283bf68f080a52f3b83a16c3953f858505f8c214/problems/PC-090312-isometric-kyfan-two-message/proof.md) · [E37 catalogue](https://openquantumproblems.com/p/E37).

Developed with OpenAI Codex (GPT-6). Original text and data CC BY 4.0. Original code Apache-2.0.
