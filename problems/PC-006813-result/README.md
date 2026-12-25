# PC-6813 · A dose-dependent connectivity bound for wrapped phase plateaux in overlapping electron scans

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Low-dose phase-wrapping plateaux in overlapping-probe electron ptychography](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6813)

**Partial result**. Partial result for a loop-free path of two-pixel exposures on a 4 by 4 object. The joint likelihood factors in edge coordinates. Redundant two-dimensional scans remain open.

Under random phase filling of disconnected components, projection and joint maximum likelihood both approach $`\pi\sqrt5/4`$ RMS radians at zero dose. Constant filling gives 0.05030 here. The connectivity bound is independent of amplitude overlap $`o`$ at fixed bridging. At small overlap, the high-dose boundary of the 90% plateau scales as $`\Theta(o^{-2})`$ for both methods by a Gaussian limit, with finer paired sweeps below. Unlike separate Gerchberg–Saxton reconstructions in [Fig. 4 of arXiv:2408.10590](https://arxiv.org/pdf/2408.10590#page=9), neither method averages separately wrapped images. Such averaging reduces the random variance by the snapshot count, an effect absent from a single joint fit. The common plateau in this example depends on how missing phases are assigned.

The plateau height depends on the phase reference, missing-data convention and averaging. No universal dose threshold for arbitrary scanning geometries or reconstruction packages is asserted.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
