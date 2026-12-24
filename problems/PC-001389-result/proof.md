# A scalar endpoint optimum and convergent finite formula for the thermal transfer frontier

The sharp minimum for every reachable specified fidelity with bounded measurable real controls, positive finite temperature and the local up/down Lindblad generator of the question. The answer is a limit of finite maximizations with explicit enclosures, not a closed elementary waveform.

The spectrum determining entropy production collapses to a single endpoint trace offset with fixed determinant. The entire reachable set of this scalar at fixed fidelity is the intersection of explicit finite interval unions. A seven-real-variable affine recursion, with a vanishing explicit fidelity padding, gives the sharp value even at boundary fidelities and has optimizing controls as subsequential limits.

## Seven real coordinates

Set $`\hbar=1`$, $`\kappa=\gamma_++\gamma_-`$ and $`p=\gamma_+/\kappa=(1+e^{\epsilon/(k_BT)})^{-1}`$. Use $`0<p<1/2`$, $`|u|\le U`$, and rates multiplying $`\mathcal D[r_\pm]`$ on the receiver, with $`\mathcal D[L]\rho=L\rho L^\dagger-\{L^\dagger L,\rho\}/2`$. Remove the free rotation for now.

For the mixed-sender input set $`x=\langle n_S\rangle`$, $`y=\langle n_R\rangle`$, $`iz=\langle s_+ r_-\rangle`$. The real part stays zero. The first three coordinates obey

```math
\dot x=2uz,\quad\dot y=-2uz-\kappa(y-p),\quad
 \dot z=u(y-x)-\kappa z/2,\qquad (x,y,z)_0=(1/2,0,0).
```

Indeed the commutator on $`s_+r_-`$ gives $`iu(n_R-n_S)`$. Its dissipative damping is $`\kappa/2`$. The double population $`d`$ obeys $`\dot d=\kappa(px-d)`$ with zero initial value, and substitution gives $`d=xy-z^2`$ identically.

Put $`C=\left(\begin{smallmatrix}x&z\\ z&y\end{smallmatrix}\right)`$. Then $`C-pI=M(C_0-pI)M^T`$ with

```math
\dot M=\begin{pmatrix}0&u\\-u&-\kappa/2\end{pmatrix}M,\quad M(0)=I.
```

Thus $`M`$ is contractive and $`\det M=e^{-\kappa t/2}`$. The output excitation probability difference for inputs one and zero is $`M_{21}^2`$, by subtracting their population equations. Write the first column as $`(s,-B)^T`$.

For the input operator $`|10\rangle\langle00|`$ in sender-first order, the expectations of $`s_-,Z_S r_-,s_-Z_R,r_-`$ with $`Z=1-2n`$ are respectively $`s,-iB,q,-iR`$. Explicitly their closed equations are

```math
\dot s=-uB,\quad\dot B=us-\kappa B/2,\quad
 \dot q=-uR-\kappa q+\kappa(1-2p)s,\quad
 \dot R=uq-\kappa R/2,\quad (s,B,q,R)_0=(1,0,1,0).
```

These follow from $`[s_+r_-+s_-r_+,s_-]=-Z_S r_-`$ and $`[s_+r_-+s_-r_+,s_- Z_R]=-r_-`$ and their exchanged versions, with $`\mathcal D_{\rm bath}^*Z_R=-\kappa(Z_R-(1-2p)I)`$. The two coherences must be distinguished at nonzero up rate.

Taking the Bell overlap gives the lab-frame fidelity

```math
F=(1+B^2+2\operatorname{Re}[-i e^{-i\epsilon\tau} R])/4
```

at the endpoint. The diagonal terms sum to one plus the excitation difference. The other terms come from the off-diagonal input operator and its adjoint. For a specification allowing optimal output phase recovery simply replace the real part by $`|R|`$ throughout.

## Scalar thermodynamic objective

Let $`a=x+y-2p`$ at the endpoint and $`D=p(1/2-p)e^{-\kappa\tau}`$. The eigenvalues of $`C`$ are

```math
\lambda_\pm=p+\tfrac12(a\pm\sqrt{a^2+4D}).
```

In the physical state the single-excitation block has eigenvalues $`\lambda_\pm-d`$ since its diagonal is $`x-d,y-d`$ and its off-diagonal has modulus $`|z|`$. The other eigenvalues are $`d,1-x-y+d`$. Thus the spectrum is the product of two Bernoulli spectra with parameters $`\lambda_\pm`$, since $`d=\lambda_+\lambda_-`$. Bare heat is exactly $`\epsilon(x+y-1/2)`$ by excitation conservation of the exchange.

The endpoint cost as a function of the single offset is

```math
\Sigma(a)=k_B[h(\lambda_+)+h(\lambda_-)-\log2]
 -(\epsilon/T)(a+2p-1/2),
```

where $`h`$ is binary entropy in nats. Both eigenvalues strictly increase with $`a`$, one above and one below $`p`$, so monotonicity is not immediate from the two entropies alone. Write $`b=\lambda_+-p>0`$, $`c=p-\lambda_->0`$, so $`bc=D`$. The derivatives are $`b/(b+c),c/(b+c)`$. Thus one loss grows while the other shrinks. To avoid assuming monotonicity, one can also note that the derivative of $`\Sigma/k_B`$ has the sign of $`b(h'(p+b)-h'(p))+c(h'(p-c)-h'(p))`$, strictly decreasing in $`a`$ because $`b`$ increases and $`c`$ decreases. Thus a minimum is attained at a smallest or largest feasible offset. Both extrema can be retained in the finite construction below.

## Sharp fiber formula

Append a constant one to the seven coordinates, writing $`\dot v=L(u)v`$ with the displayed affine equations. For each integer $`n\ge1`$ take $`h_t=\tau/n`$ and the $`n+1`$ equally spaced amplitudes in $`[-U,U]`$. Start at the stated initial vector and at each of $`n`$ steps replace every vector by all $`e^{h_t L(w)}v`$ for these amplitudes $`w`$. This recursion involves only finite matrix operations and real scalar functions. Define

```math
K=4(1+U+\kappa),\quad
 \eta_n=\tau e^{K\tau}(K^2 h_t+ U/n).
```

Keep the final vectors with $`|F-f|\le\eta_n`$. Let $`B_n`$ be their finite set of offsets $`a`$. If empty, the requested fidelity is impossible. If never empty, put

```math
\mathcal B_f=\bigcap_{n\ge1}\ \bigcup_{a\in B_n}[a-2\eta_n,a+2\eta_n].
```

The sharp answer is the minimum of the displayed scalar cost over $`\mathcal B_f`$, equivalently the **limit of its finite minima over $`B_n`$**. This is a formula in the given rates, time, bound and fidelity with no continuous control optimization left.

To prove it, use the maximum norm. The augmented generator has row norm at most $`K`$ and its control coefficient has norm at most one. On a cell replace a measurable control by its mean. The first Dyson terms match and the combined tails are bounded by $`(Kh_t)^2 e^{Kh_t}`$. Rounding the mean changes the cell propagator by at most $`(U/n)h_t e^{Kh_t}`$ by Duhamel. Telescoping gives endpoint error at most $`\eta_n`$ since the initial norm is one. The fidelity error is at most $`\eta_n`$ by $`|B|\le1`$ on both exact trajectories. The trace offset error is at most $`2\eta_n`$. Thus every true offset on the fiber lies in every indicated union.

Conversely controls are weak-star sequentially compact in the bounded ball of $`L^\infty[0,\tau]`$ and the trajectories are uniformly bounded and equicontinuous. Along a subsequence take weak-star control and uniform trajectory limits. In the integral equation the state error vanishes uniformly and the remaining control term passes to the limit by affinity, giving a genuine admissible trajectory. Applying this argument to the selected finite words proves the reverse inclusion and the feasibility criterion. Continuity of the scalar cost including zero eigenvalues proves the limit formula by approximating an optimizer for the upper limit and taking convergent subsequences of finite minimizers for the lower limit. Their limiting controls are optimal. The full reachable fidelity range is an interval by continuous interpolation of any two controls.

For explicit finite lower bounds intersect the first $`n`$ interval unions with the physical scalar domain $`0\le\lambda_-\le\lambda_+\le1`$. On each remaining closed interval lower-bound each binary entropy by the lesser endpoint entropy and the heat term by its smallest value there. Each component can be subdivided to mesh $`1/n`$. The least such bound converges to the same sharp answer by nested compactness and uniform continuity. This avoids equating a near-target protocol with an exact-target one.

## Context and sources

I use the Roadmap problem and its retained-output entropy convention. The cited communication papers provide context. The trace reduction, independent coherence equations and exact-fiber limiting construction below specialize to this exchange model. No earlier Commons solution was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1389) · [arXiv 2504.20145](https://arxiv.org/abs/2504.20145) · [arXiv 2410.14920](https://arxiv.org/abs/2410.14920) · [arXiv 2609.25934](https://arxiv.org/abs/2609.25934)
