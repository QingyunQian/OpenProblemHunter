# PC-3919 · Prospective localization of irreversible rearrangements with a speckle susceptibility map

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003919/)

A fixed map of the change of coherent intensities during a small shear probe predicts the first subsequent irreversible cage displacement in independently prepared athermal two-dimensional disk glasses. With Poisson readout at 100,000 photons per model intensity unit, the event cell outranks a random other cell with probabilities 0.608 [0.566, 0.649] and 0.666 [0.610, 0.720] for 256 and 400 disks respectively, versus a geometry-only baseline of 0.5.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Run `python3 -IB verify.py` with g++ 13 or compatible C++17 compiler and NumPy (reference 2.2.6). The no-argument path compiles in a temporary directory, runs the probe, records ranks, runs the loading experiment and scores the predictions. This took about six minutes total on a shared single CPU thread. To reanalyze the stored [ranks](ranks.txt) and [outcomes](events.txt), run `python3 -IB verify.py --cached`. The quick path checks both SHA-256 hashes. C++ floating-point trajectories can depend on compiler and platform.

To preserve separate raw records, build and run in a writable directory containing these sources.

```sh
g++ -std=c++17 -O3 -ffp-contract=off probe.cpp -o glass
./glass probe 4 192 > probe
./glass probe 5 96 >> probe
python3 -IB verify.py . register
sha256sum probe ranks
./glass events 4 192 > events
./glass events 5 96 >> events
python3 -IB verify.py .
```

Arguments to the simulator are measurement stage, cells per side and specimen count. Each probe row gives grid size, sample index, loading stage (0 or 1), cell and 48 intensities. A rank row gives grid size, photon scale (None for ideal), sample index and the one-based rank for each cell in row-major order. An outcome row gives grid size, sample index, event step (0 for the probe, 61 for censoring), zero-based event cell and maximum residual. A censored event has a sentinel cell −1 and residual 0.

## References

- Cipelletti, Martens and Ramos, [Microscopic precursors of failure in soft matter](https://arxiv.org/pdf/1909.11961), especially the discussion of space-resolved light scattering.
- Ruan, Patinet and Falk, [Predicting plastic events and quantifying the local yield surface in 3D model glasses](https://www.sciencedirect.com/science/article/pii/S0022509621003008), J. Mech. Phys. Solids 158, 104671 (2022).
- Orr et al., [Probing the Microscopic Origin of Toughness in Multiple Polymer Networks](https://arxiv.org/abs/2512.02963), for related optical precursor work.

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
