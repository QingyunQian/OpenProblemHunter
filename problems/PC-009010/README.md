# A selection-corrected cycle test for merger remnants and a sharp hidden-cutoff interval

[PC-9010 · From the primordial black-hole birth spectrum to the merger mass spectrum](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9010) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For two fully observed bins with positive weights and rates, free normalization and unrestricted first-generation shape, the two exact minimum excess fractions in the worked examples are 10/153 and 3/23. For incomplete observations we give a feasibility test with explicit support constraints. The sharp common birth-edge interval assumes detectable survival to each transported edge.

Instead of differentiating a smooth log rate, divide out the pair kernel and test products around observable cycles. Nonnegative excess permits an exact minimum-contamination calculation even when no individual event has a reliable generation label.

The disruption and selection kernel must be specified independently. Violations certify contamination or model failure, with a remnant interpretation only if the remaining channels are excluded. The test is conditional on merger rates, without sampling error.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with only the standard library required. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Bird et al., Primordial Black Hole Dark Matter](https://arxiv.org/abs/2203.08967)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

- [Rudas, Clogg and Lindsay (1994), Eq. (2)](https://doi.org/10.1111/j.2517-6161.1994.tb02004.x)
- [The geometry of rank-one tensor completion](https://arxiv.org/abs/1605.01678)
- [Crowdsourcing with Sparsely Interacting Workers](https://arxiv.org/abs/1706.06660)
- [Liu et al., Eq. (49) and subsequent discussion](https://arxiv.org/abs/1901.07672)
