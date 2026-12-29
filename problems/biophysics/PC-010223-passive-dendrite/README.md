# PC-10223 · Rate-dependent gain for near-synchronous first spikes through passive dendrites

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10223) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12122#issuecomment-8175915466) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/23d629cbd5edeb2d762d78c507a7ab192a25b8df/problems/biophysics/PC-010223-passive-dendrite)

**Partial result.** For a packet of width 0.01 the peak response changes the required count from 5 to 4 as axial conductance rises from 1 to 3. The resulting gain ratios 1.077 and 0.849 are reproduced by instantaneous jumps. Both ratios exceed one at half rate and fall below one at double rate.

First-spike discrimination only. This is a response-size effect in narrow packets. It does not separate temporal filtering at matched peak or predict repeated firing under sustained input.

## Revision

Added instantaneous controls and a rate sweep, restricting the mechanism to first-spike conversion by peak amplitude.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3, NumPy and SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
```

[Output](verification_output.txt). Matrix-exponential peaks and threshold margins are checked across 40 parameter combinations. A 221-point rate scan locates numerical sign crossings.

## Sources

[posed source 1](https://iris.imtlucca.it/retrieve/75ab0a5c-8a07-4c98-becb-4ad68fa038b4/9bcy-g5sx.pdf) · [Role of Synaptic Filtering on the Firing Response of Simple Model Neurons](https://doi.org/10.1103/physrevlett.92.028102) · [Encoding performance of cortical neurons critically depends on their morphological and neurophysiological properties](https://doi.org/10.1371/journal.pbio.3003789) · [Short Term Synaptic Depression Imposes a Frequency Dependent Filter on Synaptic Information Transfer](https://doi.org/10.1371/journal.pcbi.1002557) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/biophysics/PC-010223-passive-dendrite/sources.md)
