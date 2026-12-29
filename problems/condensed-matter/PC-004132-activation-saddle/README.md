# PC-4132 · Pressure work at the cooperative saddle and the boson-peak volume

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004132/)

A pressure derivative at a rearrangement saddle counts an extensive entropy term, even with subextensive mismatch work. A shared frozen elastic length gives a cubic near-transition trend. A quantitative bound for that mechanism separates the approximate scaling from an exact proportionality that fails on published central values.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Run `python3 verify.py` with NumPy. The verifier uses the numbered entries of Hong (2010), Table 4.1, with missing expansion coefficients marked zero and excluded where needed. Pressure repeats are reserved for a within-system test. The source PDF used for transcription has SHA-256 `9b0395d497113bb3f78c021dc257c5255c2fe670cb1523ba640c87aa70ce2de7`. No fit to a plot of the correlation is used.

## References

- [Temperature Dependence of Structural Relaxation in Glass-Forming Liquids and Polymers](https://www.mdpi.com/1099-4300/24/8/1101), Fig. 12 and the pressure puzzle.
- [Liang Hong, 2010 doctoral dissertation](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=akron1272292766&disposition=inline), Chapter IV, Tables 4.1 and 4.2, Eqs. (4.11)–(4.22) and Chapter VI.
- [Hong, Novikov and Sokolov, dynamic heterogeneities, boson peak and activation volume](https://pubmed.ncbi.nlm.nih.gov/21797373/), pressure and temperature trends.
- [Hong, Novikov and Sokolov, cooperativity and fragility](https://impact.ornl.gov/en/publications/is-there-a-connection-between-fragility-of-glass-forming-systems-/), original comparison.

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
