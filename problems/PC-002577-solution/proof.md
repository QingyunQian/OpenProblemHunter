# An energy estimate without differentiating the environment

Use root fidelity $`f`$, purified distance $`\sqrt{1-f^2}`$ and the ordinary SLD time-translation Fisher information $`F`$ (four times variance on pure states). Set $`\hbar=1`$. As usual energy conservation for unbounded observables means intertwining the unitary groups, as holds for a unitary conserving the self-adjoint total Hamiltonian. Write $`\Gamma`$ for the implementation and $`\Lambda`$ for the target. For $`u=\psi,\phi`$ let $`m_u,v_u`$ be the input energy mean and variance, and $`m'_u,v'_u`$ the corresponding **target** output moments. For any fixed real centers $`a,b`$, define

```math
B=\Delta+\sum_{u=\psi,\phi}
 \left[\sqrt{v_u+(m_u-a)^2}
 +\sqrt{v'_u+\Delta^2+(|m'_u-b|+\Delta)^2}\right].
```

One can take the two midpoints of the respective pairs of means. Then every implementation with $`0<\varepsilon\le1`$ satisfies

```math
\sqrt F\ \ge\ C/\varepsilon-B.
```

In particular this holds for the infimum cost, with the usual empty-set convention. Gibbs preservation is needed for the interpretation but the estimate holds for the larger class with the same dilation and recovery hypotheses. We use only single-state distance bounds, and moments on the stated span.

## A resource displacement lemma

Let $`K`$ generate translations of a possibly mixed resource $`\rho`$ and let $`\xi`$ purify the resource and an independent invariant bath. For each $`t`$ we may choose a unitary on the purifying references, together with the physical resource and bath translations, to obtain $`\xi_t`$ with

```math
\|\xi_t-\xi\|\le |t|\sqrt F/2+o(|t|).
```

Only finite $`F`$ needs proof. Here are details to make the infinite-dimensional convention explicit. For the local Bures definition $`F=8\lim_{t\to0}(1-f(\rho,\rho_t))/t^2`$ (or its upper limit) the estimate follows immediately by purification. For the measurement or SLD definition the following gives the required direction without assuming a twice differentiable state orbit.

Use any finite POVM on a finite-dimensional subspace spanned by domain vectors of $`K`$, adjoining the complementary projection as a flag. The probabilities along the orbit are continuously differentiable by moving the unitary to the test vectors. Mix the measurement with an arbitrarily small uniform reporting probability. Its strictly positive probabilities satisfy $`\sum_j \dot p_j^2/p_j\le F`$ at **every** time by translation covariance. This is immediate for the supremum of classical Fisher informations. In SLD form it follows from $`\dot p_j=\operatorname{Re}\operatorname{Tr}(\rho_t E_j L_t)`$ and Hilbert-Schmidt Cauchy-Schwarz applied to $`\sqrt{E_j}\sqrt{\rho_t}`$ and $`\sqrt{E_j}L_t\sqrt{\rho_t}`$, with squared norms of the latter summing to $`F`$. The formula only requires the SLD identity weakly on these effects and identity. Integrate the speed of $`(\sqrt{p_j})_j`$, then remove the uniform noise. This bounds the classical root-vector chord by $`|t|\sqrt F/2`$.

For the two compressions $`A,B_0`$ of $`\rho,\rho_t`$, the infimum of $`\sum_j\sqrt{p_j q_j}`$ on that block equals $`\|\sqrt A\sqrt{B_0}\|_1`$. Indeed for invertible blocks measure the eigenbasis of

```math
T=A^{-1/2}(A^{1/2} B_0 A^{1/2})^{1/2}A^{-1/2}.
```

Then $`TAT=B_0`$ and the sum is $`\operatorname{Tr}(AT)`$. Singular cases follow by adding positive scalar identities and taking limits in finite dimension. The opposite inequality follows by inserting the POVM in the trace-norm variational formula and using Cauchy-Schwarz. The flag contributes the geometric mean of the two missing masses. Take increasing domain subspaces capturing both supports in the limit, which is possible by density and separability of the two trace-class supports. The compressions converge in trace norm, their positive square roots in Hilbert-Schmidt norm, and the flag term vanishes. Thus $`\sqrt{2(1-f)}\le |t|\sqrt F/2`$. For the square-root continuity step one can equally use operator-norm continuity, bounded Hilbert-Schmidt norms and convergence against finite-rank tests to obtain weak Hilbert-Schmidt convergence, then convergence of the norms.

In the canonical purification the overlap optimized over reference unitaries has supremum $`f`$ by the trace-norm variational formula applied to $`\sqrt\rho\, e^{-itK}\sqrt\rho`$. One can optimize to within $`o(t^2)`$ in real overlap, using finite singular-vector lists, so no attainment issue arises. The bath purification can be fixed exactly by conjugate reference evolution. This proves the lemma. No second moment of $`K`$ in the mixed resource, or of the bath Hamiltonian, was used.

## A bounded difference on the discarded side

Include purifying registers in the environment. Let $`x=U(\psi\otimes\xi)`$ and $`y=U(\phi\otimes\xi)`$, suppressing identity extensions. The target outputs have orthogonal supports because trace distance cannot increase under the common recovery and the recovered inputs are perfectly distinguishable. With $`P`$ the support projection of the first target output and $`Q=1-P`$, applying the binary measurement and using fidelity monotonicity gives

```math
\|Qx\|\le\varepsilon,\qquad \|Py\|\le\varepsilon .
```

All output operators here act trivially on the environment.

Write $`A=H-a`$, $`D=H'-b`$. Energy conservation and the lemma give a **common** unitary $`W_t`$ on the discarded and reference spaces such that, for $`(u,z)=(\psi,x),(\phi,y)`$,

```math
(e^{-itD}\otimes W_t)z=U(e^{-itA}u\otimes\xi_t).
```

It is the discarded translation times the reference unitary times $`e^{it(a-b)}`$. There is no need for the $`W_t`$ to form a group. Subtract $`z`$ and use $`\|(e^{-itA}-I)u\|\le |t|\|Au\|`$ and its output counterpart. With $`R_t=I\otimes(W_t-I)`$,

```math
\|R_t^\dagger z\|=\|R_t z\|\le
 |t|\left(\|Au\|+\|Dz\|+\sqrt F/2\right)+o(|t|).
```

Here $`\|Dz\|`$ is well defined by the implemented second moment. Because $`R_t`$ commutes with the support projections,

```math
|\langle x,R_t y\rangle|
 \le \|R_t^\dagger x\|\|Py\|+\|Qx\|\|R_t y\|.
```

In particular the coefficient of $`\varepsilon\sqrt F`$ after division by $`|t|`$ is one.

To compute the limit use $`\langle x,y\rangle=0`$ and the exact identity

```math
\langle x,R_t y\rangle=
 \langle\psi,e^{-itA}\phi\rangle\langle\xi,\xi_t\rangle
 -\langle x,((e^{-itD}-I)\otimes W_t)y\rangle .
```

Divide by $`-it`$. The first factor in the first product vanishes at zero. In the second term move the output difference to the bra and use $`(I\otimes W_t)y\to y`$. Hence the limit is $`\langle\psi,H\phi\rangle-\langle x,H'y\rangle`$. This last output matrix element is exactly the polarized mean form for $`\Gamma`$, since this is a common linear dilation.

On the two-dimensional input span the difference between implemented and target mean forms is Hermitian with every unit-vector expectation bounded in magnitude by $`\varepsilon\Delta`$. Its operator norm, hence its off-diagonal magnitude, has that same bound. Finally

```math
\|Dz\|^2\le v'_u+\varepsilon\Delta^2+
 (|m'_u-b|+\varepsilon\Delta)^2 .
```

Combining these estimates gives $`C\le\varepsilon(\sqrt F+B)`$, as claimed. The proof also rules out exact finite-Fisher implementation at $`C>0`$.

## An infinite-dimensional example attaining the order

Take an oscillator with number operator $`N`$ and a qubit with energy $`|1\rangle\langle1|`$ at input, and the same oscillator and a zero-energy bit at output. Leave the oscillator intact and measure the qubit in the $`X`$ basis, reporting a classical bit. This preserves the Gibbs state at every positive inverse temperature. With the oscillator in its vacuum and the two $`X`$ eigenstates as inputs, recovery is immediate and $`C=1/2`$. On their span both target output moments vanish.

Use an energy ladder $`0,\ldots,L`$ in the real normalized state with amplitudes

```math
r_n=\sqrt{2/(L+2)}\sin((n+1)\pi/(L+2)).
```

In each two-dimensional total-energy block measure the symmetric and antisymmetric combinations of $`|0,n\rangle,|1,n-1\rangle`$, with fair random reports on the two singletons. This is allowed by coupling to blank zero-energy report and copy registers included in the resource. For each projector in a doublet copy its sign to both blanks, preserving the eigenvector. On each singleton append $`(|00\rangle+|11\rangle)/\sqrt2`$. These block isometries extend to conserving unitaries in each total-energy sector. Discard the copy, original qubit and ladder. A Gibbs bath may be trivial. The oscillator is untouched, and the added blanks contribute zero Fisher information.

The induced effects are $`(I\pm s X)/2`$ with $`s=\sum_{n=1}^L r_n r_{n-1}=\cos(\pi/(L+2))`$ by the sine recurrence. This is the ideal channel followed by a bit flip with probability $`p=(1-s)/2`$. Even with a reference, the output dominates $`(1-p)`$ times the target, so root fidelity is at least $`\sqrt{1-p}`$ by operator monotonicity of the square root. Equality holds for either designated input. Thus $`\varepsilon=\sin(\pi/(2(L+2)))`$, the moment discrepancies are zero and $`\sqrt F=2\,\operatorname{sd}(n)\le L`$. The lower and upper orders match. This does not assert optimality of the example's constant.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
