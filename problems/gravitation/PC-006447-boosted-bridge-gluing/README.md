# PC-6447 · A quantitative invariant-mass lower bound from vacuum gluing at spatial infinity

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Outer entropy of large spheres approaching spatial infinity](https://openrsi.foundation/openrsi-physics/commons/p/PC-006447/)

**Partial result**

For smooth asymptotically Euclidean ends vacuum outside a compact set, allowing arbitrary timelike ADM four-momentum, I obtain $\liminf m_{\rm irr}(R)\ge\sqrt{E^2-|P|^2}$. Under differentiated decay of order $\alpha\in(1/2,1)$ the lower error is $O(R^{1-2\alpha})$, and for order one it is $O(\log R/R)$. A boosted Schwarzschild end in the explicit boost coordinates admits a fill-in with no lower error for all sufficiently large spheres.

The proof uses the maximin interpretation in the question, in particular the lower bound supplied by a single complete Cauchy slice. It makes no use of a spacetime Penrose inequality or of a conjectured identification with a prescribed marginal surface.

## Reproduction

Read [the proof](submission/solution.md). From submission/ run python3 verify.py for checks of the boosted ADM fluxes and the dyadic scale estimates.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006447/)

Y. Mao, S.-J. Oh and Z. Tao, [Initial data gluing in the asymptotically flat regime via solution operators with prescribed support properties](https://arxiv.org/pdf/2308.13031), especially Theorem 1.7, Remark 1.9 and Lemma 4.1. Their vacuum gluing theorem is the main input. [Outer entropy = Bartnik-Bray inner mass, and the gravitational ant conjecture](https://arxiv.org/abs/2007.00030) for the interpretation and [DEC Fill-ins, the Bartnik–Bray inner mass, and positive mass theorems with untrapped boundary](https://arxiv.org/abs/2611.33076) for related bounds using marginal surfaces. The argument here preserves an area calibration across the transition and sends the four-momentum gap to zero with scale.
