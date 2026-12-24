# [PC-11488 · Thermodynamic inference after milestoning an already milestoned trajectory](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11488)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A nested deletion raises an exact order-two affinity to five quarters of the microscopic rate

**partial result.** Deleting one label in a nine-state ring raises an exact second-order estimate to 5/4 of the true rate although the full sequence remains lossless. Insufficient-order overestimation was already known from Schwarz, Kolomeisky and Godec. I derive the stopped-block identity in detail and give structural sufficient conditions for loss or preservation of the full sequence rate in finite bidirectional chains.

Partial result for nested milestoning. The finite-block proof assumes a finite irreducible bidirectional Markov chain. I give no universal structural classification for arbitrary stationary microscopic dynamics or incomplete detectors.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Fixed-order estimators https://arxiv.org/abs/2310.06833

Coarse observations and reversal https://arxiv.org/abs/2412.02675

Single-state milestone theory https://arxiv.org/abs/2606.17033

Prior overestimation result in Schwarz, Kolomeisky and Godec, abstract and Appendix A, https://arxiv.org/abs/2410.11819 .

Text and data CC BY 4.0. Code Apache-2.0.
