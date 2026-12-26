# PC-1187 · A great-circle kernel law for the three-dimensional rotor revival profile

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1187) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

At fixed alignment depth in thermal units, the large-angular-momentum excess splits into a quarter carried by the mean over the orbit and three quarters in the revival envelope. The latter decays with the event rate minus the great-circle mean of the gain kernel. Complete isotropic resets underestimate the peak for every fixed positive revival order at nonzero rate in this limit.

I give a line shape on the thermal width scale for a Gibbs preparation, including even or odd sectors. The gas and radiation contributions add. A second, finite-temperature construction bounds heat, angular and jump-history truncation errors.

## Reproduction

Run `python3 -B verify.py`. [Captured output](trace/check.txt) covers the first 17 Legendre ranks, relative phases along 28,812 jump paths, and the geometric split. These exact arithmetic checks supplement the analytic limiting argument.

Analytic prediction in terms of continuous isotropic orientation-only Markov kernels of finite rate. No numerical material parameters are assumed. The limit fixes the revival order, potential depth divided by temperature and dimensionless rates. Anisotropic illumination and rotational friction are outside this model.

## Sources

[Nanorotor revivals and reset model](https://doi.org/10.1088/1367-2630/aaece4), [alignment control](https://arxiv.org/abs/2110.01301) and [thermal emission](https://arxiv.org/abs/2407.01215).
