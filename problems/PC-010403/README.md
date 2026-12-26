# PC-10403 · An algebraic patch-width law for insertion above a charged dielectric in electrolyte

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10403) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For a specified monovalent solute in linear continuum water, the stripe width for one percent accuracy is 10.50 nm and for 0.1 percent it is 65.13 nm. The leading large-width error scales as inverse width.

Exact width and spacing dependence in a specified geometry, including an arbitrary exterior bound and numerical crossover scales.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Widths and tail checks](trace/check.txt).

Linear electrostatic insertion, fixed surface charge and an ion-free dielectric. No molecular hydration or charge regulation.

## Sources

[Question context](https://doi.org/10.2172/3019689), [molecular patch-spacing effects](https://doi.org/10.1021/acsnano.5c18643).
