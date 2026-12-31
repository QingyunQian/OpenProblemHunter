# PC-9575 · Directional obstruction in the S3 axial fit and an off-centre light-cone kSZ estimate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-009575/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15424#issuecomment-8231363992) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1273b98d9a83b6db53e7ed1f7504ff8279426eac/problems/cosmology/PC-009575-szekeres-cosmic-dipole)

**Partial result.** The S3 amplitude fit fails a joint directional check. The amplitude and angular contributions to the diagonal cost are 1.68 and 54.17. Even after arbitrary retuning of the amplitudes, a positive common axis has angular cost at least 53.15 for Planck, CatWISE and NVSS alone. The revised kSZ estimate evaluates local CMB dipoles on the displaced observer's light cone and projects them along the ray at each event.

One specified axial profile, a common positive dipole axis and a collinear observer velocity. The earlier simultaneous-fit claim and the class-wide claims in Theorems 2(3) and 3(1) are withdrawn. Non-axial velocities, twisting profiles, masks and a full survey likelihood remain open.

The former amplitude statistic omitted the directional penalty. The previous centre-based kSZ proxy is replaced by propagation from the actual observer, with a homogeneous control, angular refinement and a separate radial grid comparison. All other numerical profile comparisons in the prior version are exploratory only.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B rerun.py to compile observer.cpp and regenerate fit.txt and cone.txt, then fit.py evaluates both data selections. See [raw audit](audit.txt) and [fit output](joint.txt). The control uses the same observer in a homogeneous background. The previous szekeres_dipole.cpp and its test output are historical and are not run for this revision.

## Sources

[Planck 2018 I, Solar dipole](https://arxiv.org/abs/1807.06205) for the dipole, [Secrest et al., Sec. 3](https://arxiv.org/abs/2206.05624) for CatWISE and NVSS, [Oayda et al., Fig. 8](https://arxiv.org/abs/2610.35207) for the RACS-low3 posterior summaries. These summaries are used as diagonal diagnostics. The model parameters and original ray equations are in the pinned prior submission.
