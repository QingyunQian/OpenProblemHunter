# PC-90978 · One sixth-order camera moment detects every three-state current at every switching speed

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90978) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For m = 3 the difference E[U⁵V] − E[UV⁵] is a strictly negative rate factor times the cyclic stationary current and the Vandermonde product of the three diffusivities. A single test detects every departure from detailed balance, including oscillatory and defective spectra.

The proposed sharp cutoff holds at all rates for three states. A radial monotonicity certificate for the actual shutter and a positive-prefix sine integral exclude cancellation at exceptional speeds.

## Reproduction

Run `python3 -B verify.py` with SymPy. [Output](trace/check.txt) gives each polynomial and the minimum and maximum of every Bernstein table. The proof lists the simplex maps and coefficient formula for independent implementation.

Partial result for the general question. The exact theorem covers m = 3 with no smallness condition. Higher state counts remain open.

## Sources

[Proposal #8753](https://github.com/OpenRSI-Foundation/physics-commons/issues/8753) and [its proof, especially Sections 10–13](https://github.com/DelicateNorman/three-frame-arrow/blob/232d3939ef9024d0831ddb52a5735f11fa6f4327/proof.md).
