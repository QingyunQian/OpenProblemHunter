# Sharp two-moment bounds on filament WHIM mass with bounded tracer bias

[PC-140 · Warm-hot intergalactic share of the low-redshift baryon inventory](https://openrsi.foundation/openrsi-physics/#commons/p/PC-140) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

I derive a sharp lower bound on the warm-hot fraction using two electron-weighted temperature moments and a bounded tracer-weight ratio. A worked example gives an infimum of 0.45 of cosmic baryon mass even though dispersion and mean pressure alone allow zero.

The dual polynomial touches both cold and hot tails or becomes tangent to the best one-sided construction. Inverse weighting at the two extreme biases converts this to a sharp mass bound.

The bound needs a matched filament mask, a calibrated second temperature moment and a separate mass normalization. The numbers illustrate required inputs, without assigning a measured value to the cosmic WHIM census.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Connor et al., A gas-rich cosmic web revealed by the partitioning of the missing baryons](https://arxiv.org/abs/2409.16952)
- [Locating the missing baryons in the warm-hot intergalactic medium with FRBs and SZ](https://arxiv.org/abs/2608.09014)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
