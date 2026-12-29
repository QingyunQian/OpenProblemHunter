# PC-4384 · Soft-veto slopes of on-peak angular ratios with initial–final interference

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4384) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12301#issuecomment-8178553579) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/2106f41a3539b96c7fe17d271ea1b30a512a12fa/problems/PC-004384-bhabha-ratio-ew-alpha-mz)

**Partial result.** At leading soft order the bare-track Bhabha forward/backward log-ratio has a strictly negative derivative with respect to log photon-energy veto in any positive angular bin. Same-pair logs cancel and interference survives. The electron/muon comparison retains a final-state mass logarithm. All four external legs are included. Both slopes are integrated in 20 illustrative Born-weighted bins. The converted fixed and running Z pole forms agree.

A cut-dependent soft coefficient and a pole-convention check. Full finite-cut NLO and higher-order shifts, uncertainty projections and extraction precision remain open.

## Revision

The previous width bias, unmatched radiation, real-emission and loop numbers and all dependent rates, budgets and reach projections are withdrawn. A four-leg soft calculation replaces the former incoming-only treatment within its explicit soft limit.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3 and SciPy. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify_all.py
```

[Output](verification_output.txt). The script compares pole forms on and away from resonance and prints all bin slopes with the stated illustrative inputs.

## Sources

[Riembau](https://arxiv.org/abs/2501.05508), angular ratios at the Z pole. [Denner, review of electroweak radiative corrections](https://arxiv.org/abs/0709.1075), soft-photon emission. Numerical inputs below are illustrative.
