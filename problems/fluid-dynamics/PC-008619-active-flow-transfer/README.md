# PC-8619 · Sweeping rate and signed transfer in two strongly active flows

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008619/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

At activity −6, the RMS contribution from large-scale advection has the proposed fast scale while its signed transfer is small. With a factor-four cutoff, about 69% of the mean flux summed over the tested cuts comes from triads inside the band in each box. The geometric-mean time fits after multiplication by about 39. A scaled swept time gives comparable accuracy.

## Reproduce

An independent check of the two saved fields at time 4 is available with `OPENBLAS_NUM_THREADS=1 python3 -B audit.py`. [The audit](audit.py) checks the SHA-256 of [the first field of c](c4.npy) and [the first field of d](d4.npy) against the corresponding archives and recomputes all scale partitions for those fields via ordered velocity gradients. It also computes the projected shell norm via the transverse scalar component. Optional arguments `c` or `d` select a case. [Recorded errors](audit.txt) are below 4 × 10⁻⁸. This contrasts two algebraically equivalent implementations on the same discretized fields.

- Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify.py` with NumPy to analyze [case c](c.npz) and [case d](d.npz). Optional arguments are alternative NPZ filenames.
- With Python 3.12, NumPy 2.2.6 and SciPy 1.15.3, run `sh reproduce.sh OUTPUT_PARENT full` to regenerate the initial conditions, simulate, sort the transfers and verify both cases in a fresh subdirectory. Set `PYTHON` to select an interpreter. The smaller `sh reproduce.sh OUTPUT_PARENT smoke` exercises both stages and checks conservation. [The wrapper](reproduce.sh) fixes math libraries to a single thread. The production run and analysis are of order 1–2 hours on one CPU core, load dependent. Allow 250 MB of disk for both. A chaotic trajectory can vary across FFT implementations. Compare block statistics when binary hashes differ.
- [evolve.py](evolve.py) takes output folder, grid size, side, time step, seed, activity, final time and saving interval, in that order. [collect.py](collect.py) takes a single run folder and the output NPZ path. [Run logs and checksums](receipts.txt) include the end states. The two production cases are exactly the arguments in the full wrapper.
- Row `j` in the NPZ budget and SHA-256 array refers to Fourier snapshot step `10000+125*j` at time `4+0.05*j`. The file is named `uv` followed by the six-digit step and `.npy`. It stores the two real-FFT half planes in a compact rectangle. The first and last rows in the vertical frequency direction are concatenated and discarded entries are zero. The budget axes are time, quantity and shell. The quantities are energy density, cumulative advective work without λ, cumulative linear work and cumulative cubic work. The detailed array `tri` uses every fourth snapshot in c and every eighth in d. Its remaining axes are cut index in `shells`, factor (2,4,8), and quantity (IR, UV excluding IR, band, low-advector shell power, cumulative low-advector work). The c analysis used the same operations before caching repeated low-advector arrays in the final collector.

## Sources and scope

- [Mukherjee et al., Intermittency, fluctuations and maximal chaos in an emergent universal state of active turbulence](https://arxiv.org/pdf/2207.12227), especially Fig. 2 and the spectral-analysis appendix. The tested parameters and geometric-mean proposal come from this work.

Text and data CC BY 4.0. Code Apache-2.0.
