# Transporting the restricted path measure for nonlinear response with moving trial nodes

A zero-field estimator with the reach contribution, arbitrary finite response orders, and a comparison to independently restricted field-on simulations. I state the support conditions and give a continuum bridge transport for the example.

The sampling weight includes both the deformation of the full action and the Jacobian. In a two-fermion test the change to the linear coefficient relative to freezing the reach is −0.05634 with batch standard error 0.00827. The reweighted and independent symmetric quadratic differences at step 0.08 are −0.993(108) and −0.978(23).

## Estimator

Write $`X`$ for all integration variables including the reference bead. On each permutation component let $`T_A`$ carry the zero-field reach onto the target reach up to null sets, with $`T_0=I`$. Pull back the target density. With $`J_A=|\det DT_A|`$ and full dimensionless action $`S_A`$, use

```math
W_A=J_A\exp[S_0(X)-S_A(T_AX)],\quad D_A=D(T_AX),\qquad
 d(A)=\frac{\langle W_A D_A\rangle_0}{\langle W_A\rangle_0}.
```

Here $`D`$ may be any bead or time-averaged density mode. The identity follows by substitution. Expand numerator and denominator in powers of $`A`$ with coefficients $`n_j,z_j`$. Then $`d_0=n_0`$ and $`d_j=n_j-\sum_{i=1}^j z_i d_{j-i}`$, since $`z_0=1`$. Derivatives are $`j!d_j`$. This works for mixed sources by multivariate coefficient multiplication. It requires differentiation under the integral, for example integrable envelopes for the derivatives on a neighborhood of zero. At first order, with velocity $`v=\partial_A T_A|_0`$,

```math
d_1=\langle v\cdot\nabla D\rangle_0+
 \operatorname{Cov}_0(D,\nabla\cdot v-\partial_A S_A|_0-v\cdot\nabla S_0).
```

The last transport terms combined with the advected observable give exactly the flux of $`(D-d_0)e^{-S_0}v`$ through the boundary divided by the partition function, by the divergence theorem.

For smooth inequalities $`g_j(A,X)>0`$ one construction is to solve $`\nabla_X g_j\cdot v_A=-\partial_Ag_j`$ near active faces, using the minimum-norm right inverse of the active row matrix. At transverse intersections solve the stack at once. On a compact regular family choose charts excluding all nonincident faces, patch velocities by a partition of unity and integrate in $`A`$. Each moving face is invariant under the augmented flow, and the reverse flow gives the inverse. For noncompact domains a complete flow and integrability must be checked. Discontinuous changes of reach need separate treatment.

A finite-mesh fallback even with support change is to augment each zero-field draw $`X`$ by a trial path $`Y`$ sampled from a known normalized density $`q(Y|X)>0`$ on the entire target domain. Use numerator and denominator averages of $`\mathbf1_{\Gamma_A}(Y)e^{-S_A(Y)}/q(Y|X)`$ times $`D(Y)`$ and one respectively. Conditioning on $`X`$ proves the identity. This can have poor overlap. Pure multiplication on unchanged reference paths cannot recover positive mass on a newly opened region. The test below uses the transport, without any extra paths in the estimator.

## An explicit moving reach

Take two spin-polarized fermions in two dimensions, unit mass and trap frequency, $`\hbar=1`$. Put $`r=(r_1-r_2)/\sqrt2`$, $`u=(r_1+r_2)/\sqrt2`$. Use a trial Slater determinant of free Gaussian kernels of positive mass matrix $`B_A=\mathrm{diag}(0.1 e^{2cA},1)`$, $`c=2`$. Multiplying each kernel by positive one-body endpoint factors for the external potential does not change the nodes. Comparing direct and exchanged exponents gives the reach
$`r_j^T B_A r_0>0`$ for every intermediate bead. Only the identity endpoint permutation is positive. This is a deliberately field-dependent trial family. The physical kinetic action is isotropic.

Scale every relative x coordinate by $`b=e^{-c A}`$, including the reference. The inequalities are then exactly the reference ones and the Jacobian on $`M`$ independent loop beads is $`b^M`$. Use the physical potential $`2A\cos(\sqrt2 k x)`$ per particle with $`k=1.6`$. At inverse temperature two and two primitive slices put $`(x,z)`$ for the relative x beads and $`(u,v)`$ for their center counterparts. Then

```math
E=\tfrac32(x^2+z^2)-2xz,\quad
 D_b=\cos(ku)\cos(k b x)+\cos(kv)\cos(k b z),\quad
 W=b^2\exp[(1-b^2)E-4A D_b].
```

Here $`D_b`$ is the slice average of the sum of the two one-particle cosines. At zero, the log score is $`2c(E-1)-4D_1`$ and the observable derivative is $`kc[x\sin(kx)\cos(ku)+z\sin(kz)\cos(kv)]`$. Derivatives are dominated by Gaussian tails near zero. The diagonal and off-diagonal covariances of each harmonic bead pair are $`3/5`$ and $`2/5`$.

## Avoiding a singular dilation of Brownian paths

For this reach there is also an exact free-bridge transport. For fixed reference direction $`e`$ and magnitude $`l`$ let $`n_A=B_Ae/|B_Ae|`$ and $`d_A=n_A\cdot e>0`$. Send $`l`$ to $`l'=l d_0/d_A`$, keep $`e`$, and rotate the entire pinned relative bridge fluctuation $`r(t)-le`$ by the rotation taking $`n_0`$ to $`n_A`$. The new path has reference $`l'e`$. Its signed distance from the node at every time is unchanged. Isotropy preserves the conditional free bridge law. The reference integration has Jacobian $`(d_0/d_A)^2`$ in the plane, and the remaining weight uses only the difference of integrated physical potentials. This works also on a free-link mesh. Unlike the bead dilation it needs no extensive kinetic likelihood. For the harmonic trap the averaged squared radius separates into the squared mean and the centered variance. In a small field neighborhood this transport changes the potential integral by at most $`O(|A|)`$ times a constant plus the integrated squared radius and a constant times $`|A|l^2`$. The zero-field trapped Gaussian loop has a positive exponential moment of both quantities for sufficiently small coefficients, which survives restriction. This justifies local differentiation in this representation.

## Direct comparison

The standard-library script uses two independent streams of 24 batches of 12,000 unrestricted Gaussian proposals. One stream rejects only by the zero-field reach and uses the transported weights. The other imposes the target reach afresh at each field and weights by the actual cosine action alone. It reuses proposals across fields within that stream. Standard errors use batch scatter of the reported contrasts. The tests are statistical diagnostics, without a claim that the six-error tolerance is a deterministic guarantee.

At $`A=-0.08`$ the transported and direct averages are 0.58218 and 0.58308. At $`+0.08`$ they are 0.19315 and 0.19609. The central slopes at step 0.04 are −2.43783 and −2.43199. The analytic score estimator gives −2.44025 versus −2.38392 with fixed reach. The quadratic comparison uses $`[d(h)+d(-h)-2d(0)]/(2h^2)`$, so it includes finite-step bias. Full batch errors are in the output.

## Context and sources

Svensson et al. give virtual perturbation estimators in direct PIMC. The difficulty for a restricted measure is the moving support. The construction here addresses that term explicitly, including an anisotropic moving trial kernel for which the reference and target domains differ. I found no earlier Commons submission on this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6540) · [arXiv 2604.15934](https://arxiv.org/abs/2604.15934)
