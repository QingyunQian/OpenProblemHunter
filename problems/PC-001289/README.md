# PC-1289 · Opposite-pole crossing delays and clock signals from a wall encountering a screened sphere

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1289) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

For a planar quartic wall at v=0.25 and radius two wall widths, increasing the matter mass shift g from 0.4 to 4 to 12 changes the downstream crossing from about 9 to 20 to 23 in wall units. The normalized clock deficit decreases. Transmission follows substantial transient attachment in these runs.

Solve the time-dependent axisymmetric equation with the body field initially suppressed. Vary the coupling-density product, radius and speed. Compare pole and equator traces with the exact free-wall signal.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Time-domain results](trace/check.txt) include sign changes, downstream integrated clock deficits and residual fields.

Numerical solution of the stated uniform-sphere plane-wall benchmark at the listed relativistic speeds. No extrapolation to Galactic speeds or claim of an exhaustive trapping phase diagram. A finite cap delay does not imply permanent capture.

## Sources

[Stadnik](https://arxiv.org/abs/2006.00185), [prior planetary simulations](https://arxiv.org/abs/2105.01894).
