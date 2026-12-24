# PC-2920 · Finite-reference two-tone ranging beats a Bayesian bound for every coherent receiver

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Non-NOON entangled probe states surpassing the standard quantum limit in lossy interferometric radar](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2920)

**Full solution**. A specified pure-loss delay channel, finite observation budget and short ambiguity interval with all outcomes included.

At 80 percent signal and reference transmission a split squeezed probe has mean squared delay risk at most 0.69 times a lower bound for coherent probes, even allowing their optimal joint measurement. The comparison uses 100 interrogations and counts squeezing photons.

Known reflection phase and local synchronization, vacuum loss ports and a coarse initial range window are assumed. This is a constant-factor result for phase-sensitive delay sensing. It makes no global ambiguity or long-range radar claim.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
