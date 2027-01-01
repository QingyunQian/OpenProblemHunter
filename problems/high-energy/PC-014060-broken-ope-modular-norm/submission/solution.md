# PC-14060 · A local order-two modular bound for absolute OPE convergence on a vacuum moduli space

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Absolute convergence of the scalar OPE in a conformally broken vacuum](https://openrsi.foundation/openrsi-physics/commons/p/PC-014060/)

**Partial result**

The finite-norm criterion for all-distance OPE convergence, including the free scalar check, is already in arXiv:2406.02679, Sections 1 and 2.2. On the tested words my order-two bound is its Hilbert-space dual. I give a local algebra formulation, a degeneracy-summed bound, and a quantitative test for exchanging limits of preparations with the expansion.

Local normality and finite stress normalization do not by this argument imply finite sandwiched order-two divergence. I do not prove that extra hypothesis for general interacting moduli vacua, or use divergence of the norm as a counterexample.

## A test on a larger ball

Here is a conditional fixed-coupling result. It involves no expansion in the coupling, in dimensions of single traces, or in the number of particles on the branch. Write $\omega$ for the conformal vacuum, $\varphi$ for the chosen broken vacuum. Let $\mathcal A_R$ be the algebra of the double cone on the spatial ball of radius $R$ around the second insertion. Suppose the local functional obeys
$$|\varphi(A)|\le C_R\,\|\Delta_{\omega,R}^{1/4} A\Omega\|,\qquad A\in\mathcal A_R,$$
where $\Omega$ is the vacuum vector and $\Delta_{\omega,R}$ its modular operator. Require this for arbitrarily large finite $R$. No uniformity at infinite radius is needed. Use local fields affiliated with the algebra and the usual compatibility of separated Schwinger functions with smearing, including limits of bounded approximants. More precisely, the field words used below are taken as limits of local smearings with convergence in the displayed norm and convergence of their $\varphi$ matrix elements. This domain condition matters for unbounded fields. It can alternatively be imposed by taking the bound directly for the field words with their vacuum half-period norm.

This hypothesis has an independent quantum-information meaning. In a type-I regulator with faithful reference matrix $\sigma$ and test state $\rho$, the right norm is $\|\sigma^{1/4}A\sigma^{1/4}\|_2$, and the best constant is
$$C_R=\|\sigma^{-1/4}\rho\sigma^{-1/4}\|_2
=\exp(\widetilde D_2(\rho\Vert\sigma)/2).$$
This follows by Hilbert–Schmidt duality. In the continuum the inequality itself is a definition using the symmetric modular embedding and avoids any density matrix on a sharp ball. Uniform estimates under a regulator limit suffice if both pairings converge on a common core. This tests the broken state on one ball before choosing any OPE pair.

## Why this is the radial norm

Rotate the Euclidean separation into the time-zero plane. For local words supported there, the squared modular norm pairs the word with its adjoint half a vacuum modular period away. This follows from $\langle A\Omega,\Delta^{1/2}A\Omega\rangle$ by the vacuum KMS continuation, or from $\mathrm{Tr}(\sigma^{1/2}A^\dagger\sigma^{1/2}A)$ in the matrix picture. For a round ball the conformal coordinates are
$$t_E=R\sin\theta/(\cosh u+\cos\theta),\qquad
r=R\sinh u/(\cosh u+\cos\theta).$$
At $\theta=0,\pi$ the radii are $R\tanh(u/2)$ and $R\coth(u/2)$. The Weyl factors for a scalar of dimension $\Delta$ supply precisely $(R/r)^{2\Delta}$ at the reflected point. This is radial conjugation in the sphere of radius $R$. Tensor fields take the corresponding reflected indices. At the origin take the usual limit to infinity. For descendants, equality of the two pairings follows by differentiating the analytic reflected correlator, including transformation of the Jacobian. Equivalently use the modular conjugation on a double cone, whose time-zero action is inversion with adjoint. Smear first to keep the reflected supports separated. This avoids treating the divergent norm of an unsmeared field in ordinary Minkowski Hilbert space as a radial norm.

In particular $R^{\Delta_k}O_k(0)$ are orthonormal in this pairing. The functional extends by continuity to the closure of the local radial words. Bessel's inequality gives the nonperturbative estimate
$$\sum_{k\ {\rm scalar}} R^{2\Delta_k}|\langle O_k\rangle_v|^2\le C_R^2.$$
The identity consumes one unit of this bound. Every degeneracy is counted.

## Relation to the finite state at infinity

On the linear span of the words used in the expansion, quotient by the zero-norm subspace and complete in the radial norm just identified. The inequality says exactly that evaluation by the broken state extends continuously to this Hilbert space. Riesz representation supplies a vector of minimal norm equal to the optimal constant. In any orthonormal basis the sum of squared word coefficients is its squared norm by Parseval. Conversely a finite-norm state at infinity restricts to such a functional by Cauchy–Schwarz, with representing vector its projection onto the closed word span. Thus there is no weakening of (2.15)–(2.18) of arXiv:2406.02679 on these words. Requiring the bound on the entire local algebra is additional unless the relevant density and domain statements have been established. The formulation is useful precisely when one controls local preparations before passing to a limiting state.

## Absolute sum and equality are separate conclusions

Put $r=|x|$, $W=r^{\Delta_i+\Delta_j}O_i(x)O_j(0)$ and choose $r<S<R$. In the conformal vacuum denote its radial norm at $S$ by $B_{ij}(r,S)$. This is the square root of a known, finite, normalized four-point function. The radial primary projection has coefficients $g_{ij}^{k}(r/S)^{\Delta_k}$ on the normalized scalar states. Thus Cauchy–Schwarz with the larger-ball estimate gives
$$\sum_{\Delta_k>D}|g_{ij}^{k}\langle O_k\rangle_v|r^{\Delta_k}
\le C_R B_{ij}(r,S)(S/R)^D.$$
This estimate alone would permit a physical answer differing by a function flat at the origin.

To exclude that possibility, use the full radial expansion, with descendants and spins included, of the **same word**. Its orthogonal truncation $W_{\le D}$ by total dimension converges by the ordinary vacuum radial OPE theorem. A normalized component at $S$ of dimension $E$ contracts by $(S/R)^E$ in the radius-$R$ pairing. Hence
$$|\varphi(W)-\varphi(W_{\le D})|
\le C_R\|W-W_{\le D}\|_R\le C_R B_{ij}(r,S)(S/R)^D.$$
The finite truncations are local linear combinations at the center, defined by the same smearing limit. Null descendants are divided out. Translation invariance kills derivative one-points and Euclidean rotations kill all nontrivial-spin one-points. Thus the truncated functional is exactly the truncated sum in the question times $r^{\Delta_i+\Delta_j}$. Taking the limit proves equality, including any contribution beyond perturbation theory. The estimate is uniform for $r$ on compact subintervals of $(0,S)$.

## Preparing the broken state

Suppose a family $\varphi_\lambda$ of finite-charge preparations has the required local matrix-element limits, but does not have broken-vacuum translation invariance at finite $\lambda$. It suffices to bound $\limsup_\lambda C_R(\lambda)<\infty$ for each of an unbounded sequence of radii. Apply the second estimate before taking $\lambda$ to its limit. At each fixed $D$ take the finite-level limit, and only then discard spinning and derivative terms. Finally take $D$ to infinity. This avoids the invalid step of simply interchanging a large-charge limit and an infinite block sum on the strength of convergence at every fixed charge. The argument assumes the usual discrete finite-dimensional levels, or convergence of the finite spectral projections if the spectrum requires that generalization.

One can also test a proposed bound directly. If $\log C_R\le c_0+c_1 R^\alpha$ for all sufficiently large $R$, with positive constants, the norm of the one-point vector at dimension $E$ is bounded by $e^{c_0}(e\alpha c_1/E)^{E/\alpha}$ by choosing $R^\alpha=E/(\alpha c_1)$. Conversely the summed condensate inequality imposes a lower bound on every proposed $C_R$. These checks apply to normalized full multiplets, avoiding basis-dependent estimates of individual coefficients.

The unproved step is existence of the required large-ball norms or an adequate bound on their restriction to these words. Finiteness is a stronger analytic input than convergence of every finite set of local expectation values. Failure of the sufficient test would not prove divergence for a particular pair.

## Sources

- [State at infinity and OPE convergence, Eqs. (2.15)–(2.18)](https://arxiv.org/abs/2406.02679)

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014060/)

- [Official PC-014060 record](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/703.json), [moduli-space example](https://arxiv.org/abs/2406.02679), [Coulomb branch, Sec. 7](https://arxiv.org/abs/2405.19043).
- [Vacuum OPE convergence](https://arxiv.org/abs/1208.6449), [ball modular geometry](https://arxiv.org/abs/1102.0440), [sandwiched Rényi divergences in local QFT](https://arxiv.org/abs/2605.15272).

## Prior work on this problem

[Moduli Spaces in CFT, §§1, 2.2](https://arxiv.org/abs/2406.02679) gives the state-at-infinity criterion in (2.15)–(2.18) and checks the free scalar. My order-two formulation on the word span is equivalent to a bounded representing vector there. The added results are the local algebra extension test and the control of the preparation limit described above.
