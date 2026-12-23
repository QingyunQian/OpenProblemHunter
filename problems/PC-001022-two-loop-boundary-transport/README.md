# A regulated two-loop four-point coefficient from three distinct exchanged scalars

## Revised result

The coefficient at order g² of a five-field interaction is a finite sum of rational time integrals. It tests the running-slice calculation against Gaussian contractions. It neither reconstructs from lower late-time unitarity data nor proves a regulator-independent continuum limit.

### A complete regulated example

Use the expanding patch $`a=-1/(H\eta)`$ and four distinct real fields $`\phi,\chi_1,\chi_2,\chi_3`$ with effective masses squared $`2H^2>0`$. Take the interaction potential $`g\phi^2\chi_1\chi_2\chi_3/2`$. This is a formal perturbative EFT coefficient. In canonical variables $`X=a\phi`$, $`Y_j=a\chi_j`$ remove the free endpoint phase. The frequencies are $`|\mathbf k|`$ and the interaction Hamiltonian is $`g(-H\eta)X^2Y_1Y_2Y_3/2`$ integrated over space. Quantize in a comoving torus of volume $`V`$ with a finite inversion-symmetric set of nonzero Fourier modes for each field. Use orthonormal waves and the canonical kinetic operator $`-\hbar^2\Delta/2`$ in real mode coordinates. The interaction is real multiplication at real time. The Hamiltonian is symmetric on oscillator test functions and evolution is used only as a formal Dyson expansion, unitary order by order there. No de Sitter invariant UV regulator is claimed. Set bare counterterms to zero at this fixed cutoff. There are no ordering ambiguities or same-species self contractions of the three distinct internal legs. The zero classical background solves the equations, so $`S_0^{(1)}=0`$.

Work at final conformal time zero for the rescaled fields, setting all final $`Y_j=0`$. Take the vacuum on the upper imaginary past contour $`\eta=i u`$, $`u:\infty\to0`$. The free final-value solutions are $`X_k(u)=X_k(0)e^{-ku}`$. In $`\log\Psi`$ the potential insertion is $`+igH u/(2\hbar)`$ after reversing the limits. The conditional covariance is $`\hbar D_q`$ where

```math
D_q(u,v)=\frac{e^{-q|u-v|}-e^{-q(u+v)}}{2q}.
```

The second exponential enforces the final Dirichlet condition. Both the derivative jump and decay at infinity are immediate. The four external derivatives force both $`X`$ legs on each vertex to be external. Each $`Y_j`$ must connect to its own species across the two vertices. Hence $`I-V_{\rm vertices}+1=2`$ loops. The $`2!`$ assignments of each external pair cancel the two vertex halves, and the two orders cancel the Dyson factorial. For a partition with external energy sums $`A,B`$ and left spatial sum $`\mathbf P`$ the stripped coefficient of $`\log\Psi`$ is

```math
-g^2 H^2\hbar\,V^{-2}\sum_{\mathbf q_1,\mathbf q_2}
\int_0^\infty du\,dv\,uv\,e^{-Au-Bv}\prod_{j=1}^3D_{q_j}(u,v),
\quad \mathbf q_3=-\mathbf P-\mathbf q_1-\mathbf q_2 .
```

Here $`q_j=|\mathbf q_j|`$, only retained triples count, and one overall $`V^{-1}`$ times the momentum Kronecker delta has been stripped. Add the three pairings. All integrals converge absolutely by the positive external energies. The finite-mode, fixed-order calculation uses no exchange of UV or IR limits with conjugate modes.

For $`u=v+t`$ put $`Q=\sum q_j`$, $`a=A+Q`$, $`b_S=A+B+2\sum_{j\in S}q_j`$. Expanding $`\prod(1-e^{-2q_jv})`$ gives the ordered answer

```math
\frac{1}{8q_1q_2q_3}\sum_S(-1)^{|S|}\left(\frac{2}{a b_S^3}+\frac{1}{a^2 b_S^2}\right).
```

Add the reverse ordering. At $`A=B=2,q_j=1`$ the test evaluates both this expression and independent integration by parts of powers of $`1-e^{-2v}`$ via a beta integral.

### Link to running-slice evolution

The logarithm of Schrödinger evolution in these coordinates satisfies $`\partial_\eta S+(\nabla S)^2/2+V-i\hbar\Delta S/2=0`$ for $`\Psi=e^{iS/\hbar}`$. Its order-two characteristic source is $`i\Delta S_1/2-(\nabla S_1)^2/2-V_2`$. This evolution identity is standard, see [eq. (2.13)](https://arxiv.org/abs/2009.07874), [Appendix A](https://arxiv.org/abs/2103.09832) and [the cutting analysis](https://arxiv.org/abs/2308.00680). To check the solution independently, composing free Euclidean oscillators at $`u\ge v`$ propagates the conditional mean by $`e^{-q(u-v)}`$. The fluctuation variance at $`v`$ is $`\hbar\int_0^v e^{-2q(v-r)}dr`$. Their product gives exactly $`\hbar D_q`$. Iterating two multiplication insertions in this evolution therefore gives the ordered expression above. The log removes disconnected terms, none of which has the required species pairing. This verifies the running-slice coefficient directly for the stated interaction. The upper endpoint can be cut at finite Euclidean time with free preparation and then taken to infinity by exponential domination for this coefficient.

The calculation requires bulk data. A finite one-loop cubic shift changes lower three-point data and is no counterexample to unitarity reconstruction. No claim survives here about a general nonlinear characteristic in the infinite past, overlapping counterterms, covariant dimensional continuation, arbitrary masses, or existence of the requested intrinsic reconstruction.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
