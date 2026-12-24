# A skew-information residual certifies a prescribed mixed oscillator state in trace distance

Arbitrary one-mode Gaussian target with symplectic eigenvalue above one half. I give a synthesis with linear reservoir couplings and a target-specific verification functional valid even on non-Gaussian inputs of finite energy.

The sum of two skew informations and one number expectation upper-bounds squared trace distance after a target-dependent affine rescaling. A two-mode purification gap proves uniqueness. The same parameter appearing in the residual fixes the ratio of the reservoir rates.

## Fix the scale and axes

Use $`[x,p]=i`$. For target mean $`d`$ and covariance $`V`$ set $`\nu=\sqrt{\det V}>1/2`$, $`S=(V/\nu)^{1/2}`$, symplectic since its determinant is one. Write $`(Q,P)^T=S^{-1}((x,p)^T-d)`$, $`a=(Q+iP)/\sqrt2`$, $`s=\sqrt{(\nu-1/2)/(\nu+1/2)}`$. In this mode the target is $`\gamma=(1-s^2)s^{2a^\dagger a}`$.

For an actual state with finite $`n=\langle a^\dagger a\rangle`$, use the cost

```math
C_s=(1-s)^2 n+s^2-s+s(I_Q+I_P).
```

The number here uses the **target** displacement. At the target $`I_Q=I_P=\nu-\sqrt{\nu^2-1/4}=(1-s)/(2(1+s))`$, by summing neighboring thermal matrix elements. Thus each $`U`$ in the question is $`1/2`$. The common skew value fixes the scale even though the uncertainty product does not.

## Certificate beyond the Gaussian family

Write $`A=\sqrt\rho`$. Expanding the square gives

```math
C_s=\|aA-sAa\|_2^2,
```

since $`2\operatorname{Tr}A a^\dagger A a=\langle Q^2+P^2\rangle-I_Q-I_P`$. The two diagonal norm squares before weighting are $`n,n+1`$. These identities are Hilbert-Schmidt inner products of finite-norm vectors, with finite second moments justifying the quadrature sums.

Vectorize $`A`$ in the target Fock basis into a normalized two-mode vector. The residual becomes $`(a_1-sa_2^\dagger)|A\rangle`$. The mode-interchanged residual has equal norm by taking adjoints in matrix space. Dividing the two annihilators by $`\sqrt{1-s^2}`$ gives the two canonical modes of a two-mode squeeze with parameter $`\operatorname{arctanh}s`$. Their common vacuum has coefficients $`\sqrt{1-s^2}s^j`$ on $`|j,j\rangle`$, exactly $`|\sqrt\gamma\rangle`$. Their total number is at least the projection off this vacuum by unitary equivalence to ordinary number. Taking expectation and using contractivity under tracing the second mode gives

```math
\tfrac14\|\rho-\gamma\|_1^2
 \le 1-|\operatorname{Tr}\sqrt\gamma\sqrt\rho|^2
 \le 2C_s/(1-s^2).
```

Thus an upper error bar on this scalar gives a rigorous stopping criterion. The cost is zero exactly at the requested target, with no Gaussian promise on the tested state.

## Synthesis and convergence

Allow two independent vacuum input channels with programmable complex linear quadrature couplings and a linear displacement drive (equivalently affine jumps). Set their jumps to $`\sqrt{\kappa/(1-s^2)}\,a`$ and $`s\sqrt{\kappa/(1-s^2)}\,a^\dagger`$, $`\kappa>0`$. Identity offsets in jumps can equivalently be expanded into Hamiltonian drives. The stationary flux condition for the number populations is precisely the squared ratio $`s^2`$, the same ratio selected by $`aA=sAa`$.

For the symmetric displacement characteristic function $`\chi(\xi)=\langle e^{\xi a^\dagger-\bar\xi a}\rangle`$ the Lindblad equation gives

```math
\partial_t\chi=-\tfrac\kappa2(\xi\partial_\xi+\bar\xi\partial_{\bar\xi})\chi-\kappa\nu|\xi|^2\chi .
```

This follows by commuting the displacement through the two jumps using $`[a,D(\xi)]=\xi D(\xi)`$ and differentiating its normal-ordered form. Its solution is $`\chi_0(e^{-\kappa t/2}\xi)e^{-\nu(1-e^{-\kappa t})|\xi|^2}`$. It is exactly the first output of a beam splitter with thermal second input $`\gamma`$ and intensity transmission $`e^{-\kappa t}`$. At zero transmission that output is $`\gamma`$. The continuous rotation unitaries are strongly continuous, hence continuous on trace-class inputs in trace norm by finite-rank approximation. This proves global attraction and uniqueness. For Gaussian preparations the measured cost also tends to zero by continuity of the first two moments and the thermal skew formula after symplectic change of axes.

## Context and sources

I use the linear-system setting of the tutorial and the skew-information refinement of uncertainty. The target certificate below is obtained by completing two squares in Hilbert-Schmidt space. No prior Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3100) · [arXiv 2205.04080](https://arxiv.org/abs/2205.04080) · [arXiv 1303.6404](https://arxiv.org/abs/1303.6404)
