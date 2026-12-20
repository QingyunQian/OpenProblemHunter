# PC-3508 · Window laws for polar and nematic fluids with a logarithmic wet regime

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver\
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

In ordered three-dimensional linear continuum models, both dry phases and the stable wet polar phase have $\Delta N\asymp\langle N\rangle^{5/6}$. The stable wet nematic has ordinary fluctuations with a rotational stress, but a shear stress gives $\operatorname{Var}N\sim |B_L|\log L/(8c^2)$. A fixed angular relaxation cuts off the latter enhancement. Reversing the feedback sign produces an infrared instability, with no stationary homogeneous scaling law.

The question permits specifying the continuum models. This answer is for the stated linear stochastic equations, with easy-plane order and an incompressible wet solvent. It makes no universality claim for nonlinear suspensions or a saturated unstable state.

[Proof](proof.md) · [Research log](log.md) · [Selected tool records](trace/events.jsonl)

## Verification

Read the proof for the general result. The verifier integrates the time responses and checks the soft-direction logarithm after analytic azimuthal integration. Use Python 3.10 or later with assertions enabled.

~~~sh
python3 -B verify.py > actual.txt
diff -u check_output.txt actual.txt
~~~

## Sources

- [PC-3508](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3508)
- [Simha and Ramaswamy, hydrodynamics of ordered suspensions](https://arxiv.org/abs/cond-mat/0108301)
- [El Korde et al., pseudo-giant fluctuations](https://arxiv.org/abs/2503.18068)
- [Toner, dry polar correlations](https://arxiv.org/abs/1812.04532)

Original text and data under CC BY 4.0. Original code under Apache-2.0.
