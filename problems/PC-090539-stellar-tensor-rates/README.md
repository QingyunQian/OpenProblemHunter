# How long can one photon suffice?

This extends [Nataliya Polikarpova's two-copy counterexample, #3998](https://github.com/OpenRSI-Foundation/physics-commons/issues/3998). That submission already answers the yes/no question in [#3898](https://github.com/OpenRSI-Foundation/physics-commons/issues/3898). We use its radial integration and exponential-moment ideas. Our results concern arbitrary block lengths and the opposite regime of a fixed state.

Use exact minimax rank $r$ with continuous ensembles allowed, as in the question. For every integer $N\ge2$ we construct a faithful, one-mode, phase-invariant state $\rho_N$ such that

$$r(\rho_N^{\otimes j})=1\qquad(1\le j\le N).$$

Thus even the largest possible saving $N-1$ on $N$ rank-one factors is attained. On the other hand, for **each fixed** finite-mode state of finite positive rank,

$$L(\rho)=\lim_{n\to\infty}r(\rho^{\otimes n})/n>0.$$

The infimum of this rate over faithful rank-one states is zero and it is never attained. Both quantifiers matter.

## A signed coherent representation

Write $C(x)$ and $B(x)$ for the uniform phase averages of projectors onto $D(\alpha)|0\rangle$ and $D(\alpha)|1\rangle$, respectively, with $\alpha=\sqrt{Rx}\,e^{i\theta}$, $R=3/2$, $0\le x\le1$. Before averaging the latter has Bargmann function $(z-\bar\alpha)\exp(\alpha z-|\alpha|^2/2)$, hence rank one. Both averages are diagonal. With $t=Rx$ and $K_n(t)=e^{-t}t^n/n!$, the first has entries $K_n$ and the second has entries

$$\frac{(n-t)^2}{t}K_n=K_n+(t K_n')',$$

using continuity at zero and derivatives in $t$. For $f(x)=3(1-x)^2$ put $\sigma=\int_0^1 f(x) B(x)\,dx$. Two integrations by parts give

$$\sigma=\int_0^1 h(x) C(x)\,dx,\qquad h=f+(x f')'/R=3x^2+2x-1.$$

Here the derivatives on the right are in $x$. The boundary terms vanish by the factor $x$ at zero and $f(1)=f'(1)=0$. Diagonal equality suffices as the integrals converge in trace norm. Denote the integrals with weights $h_+$ and $h_-$ by $P,Q$, respectively, with $h=h_+-h_-$. The sign changes at $1/3$, with traces $32/27,5/27$. For $\epsilon=1/N$ set

$$A=P-\epsilon Q=\sigma+(1-\epsilon)Q,\qquad \rho_N=A/\operatorname{Tr} A.$$

This is positive with all diagonal entries strictly positive, by the $Q$ term.

## Assigning each negative term to its even neighbors

For $j\le N$, sum the following operators over even-size subsets $S$ of the $j$ positions, writing $s=|S|$ and using subscripts for tensor positions:

$$\epsilon^s Q_S\otimes\left[\left(1-\frac{(j-s)\epsilon}{s+1}\right)P_{S^c}
+\frac{\epsilon}{s+1}\sum_{i\notin S}\sigma_i\otimes P_{S^c\setminus\{i\}}\right].$$

All coefficients are nonnegative. Substituting $\sigma=P-Q$ restores the even term with coefficient $\epsilon^s$ and supplies $1/(s+1)$ of each neighboring negative term. Every odd subset of size $s+1$ has exactly $s+1$ such parents. Thus the sum is $A^{\otimes j}$. Divide by its trace and use the positive ensembles defining $P,Q,\sigma$. There is at most one displaced one-photon factor in each pure trajectory. This proves the upper bound without entangled components.

## Excluding rank zero

All exponential moments of total photon number are finite by compact support in the signed coherent integral. In any pure Gaussian ensemble almost every component must have finite moments for every positive integer base $b$ simultaneously, by Tonelli. The moment is the squared Bargmann norm after substituting $\sqrt b\,z$. A nonzero quadratic coefficient matrix in the Gaussian exponent makes this infinite for $b$ larger than the reciprocal of its largest singular value, by unitary Takagi coordinates and the Gaussian weight. Only coherent states remain.

Taking a one-mode marginal would then give a coherent mixture for $\rho_N$. Its nonnegative intensity law would have the same factorial photon moments (ordinary intensity moments) as the pushforward of $(h_+-\epsilon h_-)\,dx/\operatorname{Tr} A$ by $x\mapsto Rx$. These are bounded in absolute value at order $l$ by a constant times $R^l$, so the positive law is supported on $[0,R]$ by Markov's inequality. Polynomial density forces equality to the signed law, impossible on $(0,R/3)$. This proves the claimed exact ranks.

## A fixed state must eventually have linear cost

Consider $m$ modes with $[q,p]=i$ and use heterodyne outcomes in quadrature units. The set of heterodyne densities of probability mixtures of pure Gaussian states is closed and convex in $L^1$. Here are details to handle unbounded energies.

* The component laws are normals with mean $d$ and covariance $V+I/2$, for pure covariance $V$ satisfying $V\Omega V=\Omega/4$ with the usual symplectic matrix. These parameters form a closed set, since a semidefinite limit obeying that equation is invertible. Mixed Gaussian states are included as mixtures by Williamson decomposition and classical random displacements.
* For a convergent sequence of mixture densities the outcome laws are uniformly tight. For any fixed ball, outside a sufficiently large compact parameter set the component probability of the ball is at most $1/2$. Indeed projection onto a largest-variance axis bounds this probability by diameter divided by $\sqrt{2\pi}$ times the **inverse** standard deviation. With variance bounded, large means are excluded by projection along the mean. Thus the parameter laws are also tight, with outside mass bounded by twice the outside outcome probability. A weakly converging subsequence exists by Prokhorov's theorem. Continuity of the normal law gives the limiting mixture, realized by integrating pure Gaussian projectors (continuous in the parameters).
* Heterodyne is informationally complete, as the coefficients after multiplying the coherent diagonal by $\exp(|\alpha|^2)$ recover all number-basis matrix elements via derivatives in $\alpha,\bar\alpha$.

If $r(\rho)>0$, strict separation in real $L^1$, followed by an affine rescaling, therefore gives a measurable $0\le F\le1$ of an outcome with

$$a=\mathbb E_\rho F>b=\sup_{\text{Gaussian }\tau}\mathbb E_\tau F.$$

On $n$ blocks take the event that the empirical mean exceeds $b+u$, for $0<u<a-b$. Its probability under $\rho^{\otimes n}$ tends to one by independence. Under **any joint Gaussian**, conditioning on all previous heterodynes leaves the next block Gaussian, since Gaussian Wigner functions multiply and marginalize to Gaussians for this measurement. Conditional means are at most $b$. Iterating the conditional Hoeffding bound $\mathbb E[\exp(t(F-b))\mid\text{past}]\le \exp(t^2/8)$ for $t>0$ gives event probability at most $\exp(-2nu^2)$.

For $D=r(\rho^{\otimes n})$, choose an ensemble of rank at most $D$, possible by integer values. Each component is a Gaussian unitary $U$ applied to a vector of total occupation at most $D$. Indeed undo the Gaussian factor's preparation in the polynomial of creation operators acting on that Gaussian. Conjugation replaces each creation operator by an affine combination of creation and annihilation operators. For $0<\lambda<1$ put $\tau_\lambda=(1-\lambda)^{mn}\lambda^{\hat n_{\rm tot}}$. The projector onto that cutoff is dominated by $(1-\lambda)^{-mn}\lambda^{-D}\tau_\lambda$ by inspection of eigenvalues. Hence each component's event probability is at most

$$(1-\lambda)^{-mn}\lambda^{-D}\exp(-2nu^2),$$

using the joint Gaussian $U\tau_\lambda U^\dagger$. The uniform bound integrates directly, without selecting the units measurably. Subadditivity gives existence of $L$ by Fekete's lemma. Comparing to probability tending to one, taking logs, dividing by $n$, then sending $u\uparrow a-b$ gives

$$L\log(1/\lambda)+m\log(1/(1-\lambda))\ge 2(a-b)^2.$$

Choosing $\lambda$ sufficiently small gives strict positivity. In particular the constructed states have $0<L(\rho_N)\le1/N$ by subadditivity. This does not give their exact rates.

## Checks and references

Run **python3 check.py** with standard Python. It checks the signed density, masses, integration through degree 100, a negative polynomial witness for selected $N$ up to 1000, and every subset coefficient and normalization for all $j\le N\le12$. The unrestricted statements use the proofs above.

* [Polikarpova, original two-copy proof](https://github.com/polioyster-ux/stellar-rank-counterexample/blob/774e474d6d25d226f879e3ce01c7611eec6bc35b/Article.tex)
* [Chabaud and Mehraban, Section 4.1](https://quantum-journal.org/papers/q-2022-10-06-831/pdf/)
* [Hahn et al., resource framework](https://arxiv.org/abs/2410.23721)
* [Weedbrook et al., Gaussian states and measurements](https://arxiv.org/abs/1110.3234)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
