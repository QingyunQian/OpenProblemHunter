# PC-12233 · Centering sensitivity of Fourier amplitude decay across eight fixed-duration runs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012233/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14262#issuecomment-8229388152) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/8a861dc5ab34526e793f43504a2730dc52937b64/problems/fluid-dynamics/PC-012233-amplitude-memory)

**Partial result.** In eight T=40 runs the individually centered late rate exceeds the pooled rate in every pair at k=6 through 9. The paired mean excess ranges from 0.289 (SE 0.024) to 0.506 (SE 0.089). No ordering of pooled rates across shells is established.

Finite-box description only. The high-Reynolds-number mechanism and a predictive slow-regime law remain open.

Eight runs at the same duration now give between-seed uncertainty, censoring counts and within-seed centering contrasts.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B seeds.py using NumPy and SciPy with one BLAS thread. Compare [seeds.txt](seeds.txt), including every retained rate and the failed windows (nan). The simulation is chaotic, so the sample statistics are indicative and individual trajectories may vary across platforms. Earlier seed comparisons are superseded.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012233/)

[Gorbunova et al., §III C and Figs. 10–12](https://arxiv.org/pdf/2102.02858) report the modulus crossover and the minimum of the signed log derivative. [Canet's functional renormalisation group review](https://arxiv.org/abs/2205.01427) supplies the wider context of space-time correlations. The modulus budget below uses direct projection of the governing equation.

Text and data CC BY 4.0. Code Apache-2.0.
