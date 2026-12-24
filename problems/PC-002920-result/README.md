# PC-2920 · A finite-reference squeezing advantage and its certified delay and transmission window

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Non-NOON entangled probe states surpassing the standard quantum limit in lossy interferometric radar](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2920)

**Partial result**. A synchronized pure-loss model at finite energy with known reflection phase, a compact prior and all outcomes. I give an explicit advantage window and identify examples outside the certificate.

With 100 shots the split squeezed probe beats the coherent lower bound throughout the rectangle 0.04 to 0.10 in normalized half-width and 0.8 to 1 in transmission. At the first corner a single high-frequency squeezed probe already certifies a ratio below 0.52.

The advantage is due to squeezing. The two-frequency preparation creates entanglement but the comparison does not establish a need for it. Failure of the certificate below does not imply a converse on risk.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
