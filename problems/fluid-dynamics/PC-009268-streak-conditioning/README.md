# PC-9268 · Streak encounters and the two high-order ESS plateaus

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009268/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Eight short restarts probe whether hitting a localized, anisotropic vorticity region is necessary for large spatial and temporal increments. The measurements keep event frequencies, moment shares and conditional slopes separate.

## Reproduction

- Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify.py` to analyze [the moment sums](sums.npz) with NumPy. A different NPZ file can be supplied as its sole argument.
- From the saved solenoidal [fields](starts.npz), use the following single-thread commands with NumPy 2.2.6 and SciPy 1.15.3 in a fresh output directory. The five inputs to the pipeline after the script names specify the output folder, first index, exclusive stop, integration step, and statistics filename.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -B fragments.py raw 0 8 .0005
python3 -B moments.py raw repeat.npz
python3 -B verify.py repeat.npz
```

- [The fragment solver](fragments.py) validates the NPY bytes of each starting array against its digest. The eight starts are from the 320² production run in [PC-8619](https://github.com/QingyunQian/OpenProblemHunter/tree/5f25bfe7b018c65eda48ba6b901113773d9ed814/problems/fluid-dynamics/PC-008619-active-flow-transfer/), rows 0,40,…,280 of that case's archive. That directory provides the seed and full solver for the initial spin-up. This experiment uses the subsequent short trajectories, including flow and particle evolution, computed here. The original archive is unnecessary for reproduction from the saved fields.
- [The reduction](moments.py) stores one row per restart. Arrays E and L have axes restart, separation, event class, moment index. Class 0 is all samples. Classes 1–3 use either endpoint, classes 4–6 the full sampled segment, in both cases for the three masks in the solution. The last axis stores count followed by sums of powers 2 through 8. The diagnostic columns are space means of speed squared, vorticity squared, and the three area fractions. The full raw restarts take about 60 MB. Results on other floating-point implementations may differ.
- The eight restart simulations took about three minutes of CPU time and the moment reduction under a minute, with wall times about 36 and 10 minutes respectively under contention. The SHA-256 digests are `11d333fa9ce1589e92b41a3d098648d842a5a29de465630b5d12e7e4df6e8b49` (starts) and `a6bc898e29901cc3f733b5f9bf14fcf46963c43da4a2fe78e8e59aeec6248f40` (sums).

## Sources and scope

- [Kiran et al., Onset of Intermittency and Multiscaling in Active Turbulence](https://arxiv.org/pdf/2408.06950), Fig. 3 and its streak conjecture.
- [Kumar et al., A Reynolds-like Criterion for the Onset of Universal Active Turbulence](https://arxiv.org/abs/2609.39999), scope of the onset criterion.
- [Mukherjee and Mukherjee, Disentangling intermittent flow structure contributions to anomalous scaling and multifractality in turbulence](https://arxiv.org/abs/2607.26896), related filtering approach. Here the flow is unchanged when conditioning.

Text and data CC BY 4.0. Code Apache-2.0.
