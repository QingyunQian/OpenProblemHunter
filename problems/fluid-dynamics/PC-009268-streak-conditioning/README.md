# PC-9268 · Endpoint rarity and path dominance at large separations in restarted active turbulence

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009268/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14054#issuecomment-8208954132) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/624e87f599e2fdba8340aa22bcc4b74075198bb6/problems/fluid-dynamics/PC-009268-streak-conditioning)

**Partial result.** At half the box length a path through mask A carries 72.5% of the eighth transverse moment and 67.0% of the longitudinal moment. Endpoints carry about 4%. Extending time lags to one reveals substantial local-slope drift.

The spatial result is a finite-sample conditional decomposition. I withdraw the conclusion about temporal plateau conditioning. These trajectories do not establish a stable time plateau or identify its mechanism.

Following the review the range extends to half the box, with a separate longitudinal measurement for comparison to Kiran et al. and eight extended tracer continuations.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Run python3 -B long.py raw 0 8 .0005 in a fresh directory containing the supplied scripts and starts.npz. Run python3 -B extended.py raw longsums.npz and python3 -B longitudinal.py raw parallel.npz. Run python3 -B ess.py once on each NPZ filename as argument, or use the saved sums directly. Compare [transverse](long.txt) and [longitudinal](parallel.txt) logs. In each log masks 1 and 4 denote A at endpoints and along paths. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-009268/)

- [Kiran et al., Onset of Intermittency and Multiscaling in Active Turbulence](https://arxiv.org/pdf/2408.06950), Fig. 3 and its streak conjecture.
- [Kumar et al., A Reynolds-like Criterion for the Onset of Universal Active Turbulence](https://arxiv.org/abs/2609.39999), scope of the onset criterion.
- [Mukherjee and Mukherjee, Disentangling intermittent flow structure contributions to anomalous scaling and multifractality in turbulence](https://arxiv.org/abs/2607.26896), related filtering approach. Here the flow is unchanged when conditioning.

Text and data CC BY 4.0. Code Apache-2.0.
