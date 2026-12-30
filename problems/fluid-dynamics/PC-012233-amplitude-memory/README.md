# PC-12233 · Direction-pooled Fourier amplitude decay in two forced finite-box runs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-012233/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14262#issuecomment-8211023878) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/a3376bd08b33f0ed3e564c72f5e8773ffc35335f/problems/fluid-dynamics/PC-012233-amplitude-memory)

**Partial result.** Pooling at equal wavevector length changes the late k=4 rate from 1.144 to 0.659 in the original parameter set. Changing seed and duration gives 1.237. Neither pooled series is monotone across k=4 through 9.

Finite-box description only. The high-Reynolds-number mechanism and a predictive slow-regime law remain open.

The new calculation reports both centerings, separates their zero-lag variance exactly and reruns the longer seed-777 test. The earlier per-mode summaries are superseded.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B pooled.py with NumPy, SciPy and one BLAS thread. See [output](pooled.txt). This runs both simulations. Other recorded numerical files use the previous convention. Chaotic paths can vary across platforms.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-012233/)

[Gorbunova et al., §III C and Figs. 10–12](https://arxiv.org/pdf/2102.02858) report the modulus crossover and the minimum of the signed log derivative. [Canet's functional renormalisation group review](https://arxiv.org/abs/2205.01427) supplies the wider context of space-time correlations. The modulus budget below uses direct projection of the governing equation.

Text and data CC BY 4.0. Code Apache-2.0.
