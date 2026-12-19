# Chronology-sharp bounds on escaped Martian water from isotope enrichment and loss-rate caps

[PC-14752 · Partition of ancient Martian water between atmospheric escape and crustal storage](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14752) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

I obtain the full attainable escape interval for arbitrary ordering of two fractionating sinks in a closed, mixed reservoir, with pointwise bounds on the share of escape and multiple isotope anchors. The illustrative 300-to-30 metre history admits both dominance regimes even with identical final escape shares. For a 300 to 30 metre inventory with the final epoch fixed, the allowed loss to space spans approximately 45.16 to 164.83 metres.

Isotope enrichment weights losses by inverse remaining reservoir size. Rearranging the unknown escape share in log inventory gives sharp bounds and explicitly constructs both endpoint histories.

No new estimate of the Martian inventory is asserted. The calculation omits late additions, isotope exchange and atmospheric fractionation outside the specified law. External mineral and geophysical measurements must still be intersected with this feasible set.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Scheller et al., Long-term drying of Mars by sequestration of ocean-scale volumes of water in the crust](https://pubmed.ncbi.nlm.nih.gov/33727251/)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
