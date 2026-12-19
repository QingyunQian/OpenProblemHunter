# Sharp selection-corrected seed fractions with common growth and pairing delays

[PC-8586 · Identifiability of light and heavy black-hole seeds with high-redshift LISA mergers](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8586) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For an explicit two-component growth envelope the feasible fractions are the convex hull of eventwise allowed origins weighted by inverse detection probabilities. A common delay can rule out a heavy or light origin that survives separate component tests, and the identified set remains sharp with a bound on the undetectable population. In four synthetic strata the visible heavy share ranges from 7/37 to 15/37, widening to 63/370 through 86/185 with a 10% blind component.

For each component the reachable log-mass interval gives a delay interval. Intersecting the two before selection correction preserves information in the binary mass ratio that is lost by separate marginal tests.

These are population identification bounds under freely mixed histories. The four strata are synthetic, with exact observed attributes and no measurement error. No forecast of LISA event counts or posterior precision is assumed.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Volonteri, Habouzit and Colpi, The origins of massive black holes](https://arxiv.org/abs/2110.10175)
- [Volonteri et al., Weighing Black Holes in Little Red Dots with LISA](https://arxiv.org/abs/2612.03906)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
