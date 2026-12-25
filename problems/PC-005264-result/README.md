# PC-5264 · Reference-plane transport of a prescribed finite-delay polarization observable

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Derivation of non-instantaneous multi-timescale optical chirality from conserved quantities of Maxwell's equations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5264)

**Partial result**. Partial construction for a fixed reference plane and a separate bilinear obstruction. The empirical delay formula is assumed. Deriving it from Maxwell conservation principles remains open.

Translating a copy of the waveform from a fixed plane produces a conserved functional for any chosen local rule on that copy. Its value generally depends on the reference plane $`z_*`$, though it is constant in time at each fixed plane. Rigid translation gives plane independence. Pointwise density estimates do not bound the integrated charge without extra control. A separate finite-energy estimate is given below.

This is an existence construction with extra geometric data and a choice of waveform functional. It does not single out the empirical weights or produce a local covariant zilch tensor. Dark intervals require an endpoint convention.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
