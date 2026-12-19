# A selection-corrected cycle test for merger remnants and a sharp hidden-cutoff interval

[PC-9010 · From the primordial black-hole birth spectrum to the merger mass spectrum](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9010) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For a finite mass grid with known positive pair kernel and selection, the minimum detected fraction outside a first-generation model is one minus a maximum rank-one packing. I give an exact solution for a two-bin cycle, an extension to missing cells, and the sharp birth-edge interval under bounded deterministic growth. The two examples require excess fractions 10/153 and 3/23.

Instead of differentiating a smooth log rate, divide out the pair kernel and test products around observable cycles. Nonnegative excess permits an exact minimum-contamination calculation even when no individual event has a reliable generation label.

The disruption and selection kernel must be specified independently. Violations certify contamination or model failure, with a remnant interpretation only if the remaining channels are excluded. The test is conditional on merger rates, without sampling error.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Bird et al., Primordial Black Hole Dark Matter](https://arxiv.org/abs/2203.08967)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
