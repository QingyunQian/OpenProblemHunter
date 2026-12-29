# PC-11842 · Uniform exit from a continuously visible vortex lattice on compact rotating scans

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11842) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12108#issuecomment-8175700123) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/d386d90666b6cb6cb62274289ea9dbb0f86152f4/problems/fluid-dynamics/PC-011842-forced-lattice-exit)

**Partial result.** For continuous-time Galerkin dynamics with fixed positive energy injection and viscosity, uninterrupted lattice lifetime has a common exponential tail on compact positive Rossby and aspect-ratio scans at bounded initial energy. A rank-independent shell estimate handles modes entering or leaving the forcing band. Stationary states with repeatedly re-formed and mostly intact lattices remain possible.

This rules out a divergence on interior curves for fixed positive absolute or total-relative visibility thresholds. It leaves renewed order, singular limits, and continuum solutions lacking the specified energy inequalities open.

## Revision

Added uniform constants, including a bounded pulse lift across shell changes, and distinguished the survival estimate from earlier accessibility and ergodicity theorems.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
```

[Output](verification_output.txt). Exact rational tests check the killed drift with the same radius as the proof. The compact-set argument uses a Brownian tube bound and requires no numerical estimate of very rare events.

## Sources

[Stability of vortex lattices in rotating flows](https://doi.org/10.1103/k8zw-s6kj) · [Preprint, sections II and V](https://arxiv.org/abs/2510.06374) · [Hairer and Mattingly](https://annals.math.princeton.edu/2006/164-3/p07) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/fluid-dynamics/PC-011842-forced-lattice-exit/sources.md)

The quiet return step follows the small-noise accessibility argument of E and Mattingly (2001), Lemma 3.1, used by [Hairer and Mattingly, proof of Corollary 4.2](https://arxiv.org/pdf/math/0406087#page=15). [Romito](https://arxiv.org/abs/math/0210082) develops irreducibility and ergodicity for 3D Galerkin Navier–Stokes under hypotheses on the forced modes. I use neither a determining set nor uniqueness of an invariant law. The additions here are the pulse for relative lattice contrast, the killed energy estimate and its uniformity through changes of shell membership in the rotating scan.
