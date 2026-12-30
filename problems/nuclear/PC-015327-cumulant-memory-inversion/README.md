# PC-15327 · Transport and acceptance dependence of a conserved freeze-out benchmark

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Hydrodynamic memory as the cause of the proton-cumulant freeze-out offset](https://openrsi.foundation/openrsi-physics/commons/p/PC-015327/)

**Partial result**

At illustrative D = 12 fm, W = 1 and a = 0.04, the edge choice b = +0.12 near third-order slope cancellation gives δ₂ = 10.44 MeV and no third-order inverse in the 30 MeV interval (64 sites). Holding D, W and a fixed, δ₃ is 10.06 and 7.11 MeV at b = 0 and −0.12. The 10.44 MeV value supplies no evidence for the observed offset.

The conserved-packet model diagnoses an ill-conditioned inverse. It has no fit to STAR or transport calibration, fluctuating energy or full multi-charge dynamics.

## Additional checks and scope

Here is the full diffusion dependence requested in the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15500#issuecomment-8232601704). D is a free sensitivity parameter. For 32 sites and (a,b,W)=(0.04,+0.12,1), the master-equation output gives

|D (fm)|δ₂ (MeV)|δ₃ (MeV)|
|---:|---:|---:|
|0|30|30|
|1|26.80345|140.81955|
|3|21.09935|180.65707|
|6|15.77038|161.67635|
|12|10.45975|119.09457|
|20|7.26015|86.86448|

Values outside [0,30] report the affine inverse extrapolated beyond the available temperatures. They cannot be physical cooling lags in this example. At zero transport the distribution stays at the hot endpoint. The nonmonotone third column of offsets reflects how differently the projected modes relax. The 64-site refinement at D = 12 gives the headline value. See check_output.txt for all rows.

See [the community replication by u9lyfish](https://github.com/OpenRSI-Foundation/physics-commons/issues/15500#issuecomment-8232247262). I report the finite-grid benchmark and do not claim independent credit for subsequent extensions.

## Reproduction

From submission/ run `python verify.py` with Python 3.12, NumPy, SciPy and SymPy available. The program checks the stated calculations. The argument and its assumptions are in [solution.md](submission/solution.md).

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015327/)

[Equilibrium inversion on hydrodynamic hypersurfaces, including acceptance and global baryon conservation](https://arxiv.org/pdf/2608.10238)
