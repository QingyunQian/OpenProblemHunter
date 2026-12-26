# PC-2111 · A one-ebit jump excludes faithful lower bounds computable from general channel data

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2111) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

No in the standard computable-analysis model for arbitrary real channel entries. Even a lower-semicontinuous faithful lower bound is impossible. I give a fixed qutrit-input affine family whose exact cost is zero for $0\le\alpha<1$ and exactly one ebit at $\alpha=1$.

The channel combines two local identity tests and a coherent two-dimensional subspace. The tests fix the marginal message entropies across product inputs. Conditional mutual information then bounds the change of post-exchange entanglement by twice the initial pure-state entropy. An explicit one-ebit protocol saturates the resulting lower bound. A family of finite level shifts realizes the approaching channels exactly with no preshared entanglement. A finite-query argument excludes a faithful bound even without a complexity requirement.

## Reproduction

Run `python3 verify.py`. The standard-library script expands the Bell protocol and the first four finite shift protocols using rational coefficients. See [output](trace/check.txt).

The model accepts Choi entries to arbitrary requested precision with certified errors. A restriction to symbolic inputs equipped with a discontinuous exact equality oracle is outside this conclusion. There is no uniform cap on finite message dimensions. This is the exact cost in the question.

## Sources

- [Scrambling leads to entanglement cost in NLQC, Sec. 6](https://arxiv.org/pdf/2611.23378#page=19) and [Lower bounds on non-local computation from controllable correlation](https://arxiv.org/abs/2602.00255).
- [van Dam and Hayden, Embezzling Entangled Quantum States](https://arxiv.org/abs/quant-ph/0201041) for the catalyst idea.
