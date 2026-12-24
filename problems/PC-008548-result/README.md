# PC-8548 · A fixed dispersive potential closes the three-state isolation gap along a thin-torus sequence

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Stability of a gapped vortexable Laughlin parent under dispersion and interaction changes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8548)

**Negative result**. The uniform-in-size and uniform-in-perturbation assertion as written, with no aspect ratio constraint. I use a fixed small circumference and a growing length, with constant positive envelope.

For a single periodic one-body potential of norm one and $`W=0`$, there are $`0<\epsilon_N\le C/N`$ for which $`E_4-E_3\le C'/\sqrt N`$. The unperturbed neutral gap is uniform. The example uses a published thin-torus preprint as a mathematical input. It does not decide stability on tori whose two lengths both tend to infinity.

This answers the stated sequence-of-perturbations test. A bounded-aspect-ratio version, or a question about each separate fixed nonzero amplitude with a size threshold allowed to depend on that amplitude, would have stronger geometric or different logical hypotheses.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.

The quantitative appendix gives the projected pair normalization, absolute interaction sums, gap input, fixed parameter in terms of the cited stability constants, and explicit bounds for both physical commutators.
