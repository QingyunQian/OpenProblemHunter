# Anisotropic certainty partners beyond projections and rigidity with a protected tensor factor

Partial result: (1) a non-expectation class on the trivial inclusion $`N=\mathbb C I \subset B(H)`$, with its trace-adjoint partner. On $`\mathbb C I \subset B(H)`$ every unital channel is trivially an $`N`$-bimodule map, and any channel covariant under a group acting transitively on pure states (for example, the ordinary depolarizing channel $`D_t`$ with partner $`D_t`$, giving $`-2\log(t+(1-t)/d)`$) already satisfies the certainty identity; the skew-transpose map $`\Phi_z`$ is a $`\mathrm{USp}(d)`$-covariant instance of this mechanism, and non-trivial connected inclusions ($`N\neq\mathbb C I, N\neq M`$) remain open. (2) Separately, on the proper tensor-factor inclusion $`B(A)\otimes I\subset B(A\otimes B)`$, a rigidity result ruling out non-expectation solutions only within the two-parameter family $`(\mathrm{id}_A\otimes D_t, D_s)`$—not for $`N`$-bimodule channels on connected inclusions in general, leaving the problem's general no-go question open.

Skew-unitary transpose perturbations have exact certainty number $`(d+z)^2`$ with their trace adjoints on $`\mathbb C I\subset B(H)`$. Within the two-parameter family $`(\mathrm{id}_A\otimes D_t, D_s)`$ on $`B(A)\otimes I\subset B(A\otimes B)`$, constancy forces both channels to erase or both to retain the other factor. The obstruction is an unmatched small-Schmidt-weight logarithm.

## Connected example with a trace-adjoint partner

Let $`d\ge4`$ be even, $`H=\mathbb C^d`$, $`M=B(H)`$ and $`N=\mathbb C I`$. Then $`N'=B(H)`$ and $`M'=\mathbb C I`$. Choose any skew-symmetric unitary $`W`$ (for example a direct sum of real two-dimensional quarter turns). In a fixed basis take the Heisenberg channel and partner

```math
\Phi_z(X)=\frac{\operatorname{Tr}(X)I+z W X^T W^\dagger}{d+z},
 \qquad \Phi'=\Phi_z^\dagger,\qquad 0<|z|<1,\quad z\in\mathbb R ,
```

where the adjoint is for the ordinary trace pairing. The Choi numerator is identity plus $`z`$ times a unitary conjugate of swap, hence strictly positive. The map preserves trace and identity. The transpose conjugation $`R`$ is an involutive Hilbert-Schmidt isometry since $`W\bar W=-I`$. It is thus self-adjoint, so both preduals act by the same formula. On the traceless space the channel is a strict nonzero contraction times the isometry. In particular its fixed algebra is exactly $`N`$ and it is not idempotent. The map is anisotropic since it directs a distinguished output correction along $`W\bar\psi`$ rather than along the input $`\psi`$.

For $`P=|\psi\rangle\langle\psi|`$, skew symmetry gives $`\langle\psi,W\bar\psi\rangle=0`$. Therefore $`\Phi_z(P)`$ has $`\psi`$ as an eigenvector of eigenvalue $`1/(d+z)`$. The two relative entropies each equal $`\log(d+z)`$ on every pure state, proving the assertion. At $`z=0`$ this convention recovers $`d^2`$. The construction also works for convex mixtures of the transpose directions at fixed $`z`$ whenever the traceless action is nonzero, since every added term annihilates the input ray and the strict contraction bound persists.

## Rigidity when a factor is protected

Now take $`M=B(A\otimes B)`$ and $`N=B(A)\otimes I`$, with $`\dim A\ge2`$, $`\dim B=d\ge2`$. Let

```math
D_t(X)=tX+(1-t)\operatorname{Tr}(X)I/d,\qquad
 \Phi=\mathrm{id}_A\otimes D_t,\qquad \Phi'=D_s\ \text{on}\ N'=B(B) .
```

Allow the entire CP ranges $`-1/(d^2-1)\le t,s\le1`$, from the Choi eigenvalues. These are the unitarily covariant choices on the noisy factor, since the traceless matrices form an irreducible conjugation module. Both maps equal their trace adjoints. Constancy holds exactly for $`(t,s)=(0,0),(1,1)`$.

To prove necessity, use a pure vector with Schmidt weights $`1-x,x`$ and put $`v=(\sqrt{1-x},\sqrt x)^T`$. On the correlated subspace spanned by $`|00\rangle,|11\rangle`$ the first output is

```math
K=t vv^T+a\,\operatorname{diag}(1-x,x),\qquad
 a=(1-t)/d,\quad b=t+a>0 .
```

There are no couplings to its orthogonal complement. If $`d=2,t=-1/3`$, the matrix is one third times the projector onto $`(\sqrt{1-x},-\sqrt x)^T`$, so the first loss diverges at $`0<x<1`$ while product inputs have finite losses. Exclude that case. For $`t<1`$ its small eigenvalue is $`a(a+2t)x/b+O(x^2)`$ by trace and determinant, with positive coefficient also at the remaining CP boundaries since $`a+2t\ge(d-2)/(d^2-1)`$. Its normalized small eigenvector has components $`(-t\sqrt x/b+O(x^{3/2}),1+O(x))`$, giving squared overlap $`(a/b)^2 x+O(x^2)`$ with $`v`$. Thus the first loss is

```math
-v^T\log K\, v=-\log b-(a/b)^2 x\log x+O(x).
```

At $`t=1`$ it is zero, agreeing with the zero logarithmic coefficient. For $`s<1`$ the second loss is

```math
\sum_{p=1-x,x}p\log\frac{p}{s p+(1-s)/d}
 =-\log(s+(1-s)/d)+x\log x+O(x),
```

where both Schmidt entries are counted with multiplicity. At $`s=1`$ it vanishes. Consequently if $`s=1`$ then $`t=1`$, and otherwise $`a/b=1`$, so $`t=0`$.

For $`t=0`$ the first loss is $`\log d+H(\rho_B)`$. After addition the sum is $`\log d-\sum_i p_i\log(s p_i+(1-s)/d)`$. Comparing a product vector to equal Schmidt weights on two levels forces $`s=0`$. Conversely both erasures give $`2\log d`$ for every pure state, while both identities give zero. These are conditional expectations onto their respective ranges. If the fixed algebra must equal the protected factor, only erasure remains in this class.

## Context and sources

Magán and Pontello provide the conditional-expectation identity. Here the positive construction uses an antisymmetric transpose direction invisible to the tested pure ray, and the factor obstruction tests rank-two Schmidt spectra. I found no preceding Commons submission.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15745) · [arXiv 2005.01760](https://arxiv.org/abs/2005.01760)
