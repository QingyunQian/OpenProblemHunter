# Work and verification log

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

The [proof](README.md) is analytic. Its scope is the local displacement and readout model in [channels.md](channels.md). The submission includes a [dated activity record](trace/README.md).

## Scope checks

* The earlier [#10729](https://github.com/OpenRSI-Foundation/physics-commons/issues/10729) used an outer discrete code. The present suppression is an estimate on one distributed canonical pair for general bounded-moment logical inputs. The only two-dimensional restriction is that of the target quantum computation.
* A gain that is too large per round can invalidate a physical-site bound. If the squared gain is two, the reset age distribution and amplification have equal and opposite exponential factors. The test below checks this failure as well as the chosen smaller gain.
* The relative coordinates after the latest full neutral cycle have finite correlated positions. Omitting their variance factor in the direct nonlinear gate would attenuate the desired phase to zero at nonzero frequency as the physical frequency grows.
* Direct preparation by rescaling a noisy vacuum would leave a mixed state. The two-block initialization uses a finite-input approximation with a tail estimate. There is no conditioning on a rare outcome.
* The optional fixed-frequency proof keeps the position contribution small by choosing the frequencies of its logical trigonometric polynomial before increasing the block size. It gives a separate rate for the physical error at fixed synthesis. The first proof's growing physical frequency is incompatible with that faster scale.

## Reproduction

Run `python3 -IB -Werror check.py` with Python 3.12.3 and compare with [checked.txt](checked.txt). The script has no third-party dependencies. Two remote CPU runs gave identical output.

1. Compare a physical covariance update by explicit pair beam splitters, tracing out differences, reinitializing and charging noise to every layer with the Walsh prediction. The tests cover both quadratures, three noise values, seven block sizes through 128 and 840 rounds. The homodyne outcome for the discarded difference is marginalized.
2. Compare the nonlinear phase second moment from the physical covariance with its calibrated exponential formula using all entries, including off-diagonal terms. The tests include a control for the missing calibration.
3. Check survival-age sums, including the larger-gain negative control, and two preparation gains at each of eight sizes using scalar recurrences. The largest sizes here use formulas for populations only. They are not simulations of that many physical modes.
4. Check the exact Fourier rows, their commutator, the cancellation of the resource position and the failure with the wrong feedback sign. Also check the amplified readout noise factor.
5. Check the finite labels of the initialization map and the fixed-frequency gain and harmonic identities.

These are error-detection tests for parts of the calculation. No numerical approximation proves the limiting channel bound, strong convergence of the synthesis, or the uniform energy theorem. This problem has no official checking program.

## Revision · 2026-12-30

The conclusion holds for every fixed finite variance $\nu\ge0$ in the one-quadrature memory and gate model. The value one was an arbitrary normalization. No finite threshold is identified. Difference-mode syndrome outcomes are discarded. The separate homodyne outcomes for implementing logical gates still drive feedforward. This leaves noise in both quadratures during waits and gates unresolved.
