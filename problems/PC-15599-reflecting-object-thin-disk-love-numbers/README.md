# PC-15599 · Polar m = ±2 thin-disk finite parts with both radial branches, excluding m = 0, ±1

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15599) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11218#issuecomment-8161011561) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-15599-reflecting-object-thin-disk-love-numbers)

**Partial result.** In the leading quadrupolar Euler model the full decaying-power constant is 7475/1024. Removing the entire running growing branch gives 9071/1024. The difference is the logarithmic coefficient divided by five.

Partial result for the leading polar quadrupole with m = ±2 only. The axisymmetric radial pole, the m = ±1 vertical resonance, finite-radius matching and exact Love numbers are unresolved.

## Revision

Incorporated the missing growing-branch tail, identified both subtraction conventions and withdrew all unsupported resonant and exact claims.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 with SymPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B finite_part.py
```

[Output](verification_output.txt). Differentiates the primitive, expands at infinity and checks both finite parts in rational arithmetic.

## Sources

- A. Chowdhury, C. Singha, K. Bamba, and S. Chakraborty, "Tidal deformation of an accreting compact object", Phys. Rev. D 114, 124016 (2026): https://arxiv.org/abs/2607.24938
- M. J. Rodriguez, L. Santoni, and A. R. Solomon, "Love numbers of black holes and compact objects" (2026): https://arxiv.org/abs/2604.08653
- E. Cannizzaro, V. De Luca, and P. Pani, "Tidal deformability of black holes surrounded by thin accretion disks", Phys. Rev. D 110, 123004 (2024): https://arxiv.org/abs/2408.14208
- P. Kotlarik and D. Kofron, "Black hole encircled by a thin disk: fully relativistic solution", Astrophys. J. 941, 25 (2022): https://arxiv.org/abs/2211.04823
- V. Cardoso, E. Franzin, A. Maselli, P. Pani, and G. Raposo, "Testing strong-field gravity with tidal Love numbers", Phys. Rev. D 95, 084014 (2017): https://arxiv.org/abs/1701.01116
