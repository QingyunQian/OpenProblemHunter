# PC-11590 · Count dependence of within-raster damage selection for a virtual phase screen

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11590) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** In twelve noise trials on one simulated screen, damage selection improves relative phase error at 10⁴ and 10⁵ electrons per position but worsens it at 270, 1000 and 3000. At 30 e⁻/Å² with assumed 1 Å pixels, mean relative error rises from 1.498 to 2.119 and 5 of 12 undamaged trials select damage.

A high-count improvement for one phase-only object with a known probe. The count scan holds the total normalized fading law fixed. No low-dose cryogenic performance is established.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9711#issuecomment-8112490832) suggested the fluence controls and identified the small-count reversal. The new calculations reproduce it.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify.py` with NumPy and SciPy. See [reference output](trace/check.txt). Compare the rounded means and paired wins. Optimizer tolerances and random number libraries may affect final digits.

## Sources

[Dose diffusion](https://doi.org/10.1111/jmi.13351), [space-time ptychography](https://doi.org/10.1038/s41467-026-75092-8), [electron ptychography](https://doi.org/10.1038/s41467-024-52403-5), [fractionated acquisition](https://doi.org/10.21203/rs.3.rs-7482155/v1).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9711#issuecomment-8112490832) · [Revised argument](proof.md)
