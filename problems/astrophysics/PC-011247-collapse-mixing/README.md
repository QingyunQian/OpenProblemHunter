# PC-11247 · Turbulent transport weakens flux-frozen amplification in a dynamo-free collapse

**Partial result.** In the planar collapse model, mixing increases the loss of the mean-zero axial fluctuation relative to direct diffusion of the initial mode. A uniform axial field undergoes exactly flux-frozen compression. The normal field is a passive scalar in the rescaled variables. The fixed-time deficit disappears in the ideal limit, so high magnetic Reynolds number amplification remains open.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011247/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

An exact axial-field sector of two-dimensional self-gravitating contraction isolates the excess magnetic loss due to turbulent mixing. The rms field can grow strictly more slowly than both ideal compression and unmixed resistive compression. Nonlinear vorticity runs illustrate the effect with explicit control simulations.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Galactic Dynamos](https://arxiv.org/abs/2211.03476) raises the distinction between contraction and dynamo amplification. [Magnetic field amplification during a turbulent collapse](https://arxiv.org/pdf/2505.02885), particularly its weak-growth runs, motivates a test excluding dynamo action identically.
* [Amplification and saturation in primordial gas clouds](https://arxiv.org/abs/2401.09739) gives the contrasting context of turbulent amplification with a dynamo. The construction here concerns finite-diffusivity axial flux in a plane.

Text and data CC BY 4.0. Code Apache-2.0.
