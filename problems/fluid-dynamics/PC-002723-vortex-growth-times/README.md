# PC-2723 · A matched 40 percent onset test for active and inertial vortex flows

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002723/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For the finite periodic active model the normalized curves are close to within a few percent RMS. Scaling time by the 40% threshold provides no improvement over a common time axis. This threshold precedes the formation of a polar vortex lattice. The contrast with the inertial gas is measured at the same enstrophy fraction.

## Reproduce

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B verify.py` with NumPy to analyze [46 histories](curves.npz). Optional first argument is an alternative archive. The three stages including complete regeneration use the following single-thread commands from this directory. Use a fresh output folder. The reference system had g++ 13.3.0, the Linux single-precision FFTW3 runtime, Python 3.12 and NumPy 2.2.6. Allow roughly eight CPU minutes for all trajectories and reduction. Chaotic paths and their hashes can differ across platforms.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 LC_ALL=C
mkdir run
g++ -O3 -std=c++17 flow.cpp -l:libfftw3f.so.3 -o run-flow
for s in 101 102 103 104 105 106 107 108 109 110
do
    for a in .76 .79 .82 .85
    do
        ./run-flow 64 6.5 "$a" .005 "$s" 400 7 > "run/m$a-$s"
    done
done
for s in 101 102
do
    for a in .76 .79 .82
    do
        ./run-flow 80 6.5 "$a" .0025 "$s" 400 7 > "run/r$a-$s"
    done
done
python3 -B collect.py run repeat.npz > repeat.txt
python3 -B verify.py repeat.npz
```

* [The solver](flow.cpp) takes mesh size, side divided by 2π, activity, step, integer seed, stop time and advection coefficient. Its output columns are time, mean squared vorticity, mean squared speed, enstrophy share of the three strongest conjugate pairs, share of the third, sixth angular Fourier coefficient magnitude of the enstrophy distribution, vorticity skewness and then triples of signed extremal vorticity and normalized core coordinates.
* [The collector](collect.py) takes the raw folder and an output NPZ path. It preserves the first seven entries of each row and appends the core count of the polarity selected by the sign of the sum of core vorticities, its fraction of all cores, and sixfold orientational order. Core diagnostics are zero for fewer than seven detected extrema. Each array is labeled by its source filename. [The receipts](raw.txt) report per-file SHA-256 and selected final-window summaries.
* The inertial comparison uses representative points of the published Fig. 3c and its authors' regression. To inspect the pixel calibration used in the verifier, run `pdftoppm -png -r 210 -singlefile -f 9 -l 9 -x 190 -y 165 -W 1100 -H 805 paper.pdf plot` on the linked arXiv 2308.08789 manuscript (SHA-256 `78ec81d4270a66b81dfa268e0dc95818c04085568cca9952e1ba2ff39e012f72`). The estimates are read from panel c of this crop.

## Sources and scope

- [van Kan, Phase Transitions in Anisotropic Turbulence](https://arxiv.org/pdf/2408.02844), discussion of forced shielded vortices and the active-fluid connection.
- [van Kan, Favier, Julien and Knobloch, From a vortex gas to a vortex crystal in instability-driven two-dimensional turbulence](https://arxiv.org/pdf/2308.08789), equations 2.3–2.5, Fig. 3 and Section 3 for the inertial times and threshold.
- [James, Suchla, Dunkel and Wilczek, Emergence and melting of active vortex crystals](https://arxiv.org/pdf/2005.06217), Eq. 1, Fig. 2 and simulation parameters. The present finite box and order test are specified separately.

Text and data CC BY 4.0. Code Apache-2.0.
