# PC-8785 | A six-point obstruction to the finite harmonic prescription

**Result.** For every finite $q\ge1$ and nonzero gravitational coupling, a five-point residue required by the four-gluon answer is incompatible with physical positive-state sewing at six points. This holds even if the four-point partial waves pass every positivity test. It precedes any choice of images of depth-two periods.

We specify the meaning of tree factorization used here.

* Tree amplitudes continue meromorphically, with ordinary simple channel poles and no extra singular divisors near the intersections used below. Products of poles in overlapping channels are **allowed**. The massless three-point couplings are those of the theory in the question.
* A physical pole sews lower on-shell amplitudes by summing over the positive-metric one-particle states with that mass, with the conjugate subprocess on the elastic diagonal. Use ordinary spin partial sums at generic real regular kinematics. We also give the version for distributional convergence in relative rotations at fixed generic subprocess kinematics. Multiplicity sums at each spin are Hilbert contractions. We do not assume that the sum of production probabilities over spins is finite.

These conditions distinguish a physical tree extension from formal low-energy identities or an assignment of values by analytic continuation of divergent state sums. The latter alternatives are outside the obstruction.

## 1. A compulsory five-point singularity

Use units in which the first mass squared is one and put $M=q$ (a squared mass). Write all labels outgoing in amplitudes. Use the conventions of [Chiang, Huang and Weng, §§2.2 and 4.3](https://arxiv.org/pdf/2610.12318). For four gluons of the **same** normalized generator $A$, all three single traces coincide and their coefficient vanishes by $s+t+u=0$. The reduced amplitude is

$$
-\kappa^2 W_q(s,t,u)\sum_{v=s,t,u}\frac1{v(1+v)},\qquad
W_q=\prod_{j=1}^q\prod_{v=s,t,u}\frac{j+v}{j-v}.
$$

At $`(s,t,u)=(M,M,-2M)`$ its double residue is nonzero. No numerator vanishes, and the rational sum is $`2/[M(1+M)]+1/[2M(2M-1)]`$. Using the **last** level avoids an accidental zero. In the ordering $`(P^-,5^-,3^+,4^+)`$ the component multiplier $`\langle P5\rangle^2[34]^2`$ is nonzero there, taking $`s=s_{34}, t=s_{45}`$ up to a permutation.

Now attach a three-point amplitude at the $P$ leg. For nonabelian $`SO(N)`$ with $g\ne0$ take $1^-,2^-$ of orthogonal generators with commutator proportional to $A$ (use rotations in planes 13 and 32 for $A$ in plane 12). The two-gluon singlet coupling vanishes and the holomorphic three-gluon vertex with the third helicity positive is nonzero on $`[12]=0`$. Alternatively take $1$ a negative-helicity graviton and $2$ a negative-helicity gluon of color $A$. Equation (2.6) gives the factor $\kappa\langle12\rangle^4/\langle2\,{-P}\rangle^2$ up to phase, with the positive-helicity internal gluon. This version also works without a nonabelian splitting. In either case the multiplet and degree in the three-point vertex select exactly the required internal component.

With $`P=p_1+p_2`$ the coefficient of

$$
\frac{1}{s_{12}(s_{34}-M)(s_{45}-M)}
$$

is therefore nonzero. This uses factorization only at the massless pole followed by the known four-point formula. To see that the divisors can be separated, first fix the nondegenerate complex four-point configuration, then split $P$ with proportional square spinors and generic angle spinors adding to the required one after rescaling. The other pair invariants involving 1 or 2 can avoid all poles. Here $`s_{35}=-2M`$. The massless divisor is smooth on this branch with $\langle12\rangle\ne0$. The three stated channel coordinates are independent. Multiplying by their three denominators gives a holomorphic germ, so reversing the residue order gives the same coefficient.

In particular the $`s_{34}=M`$ residue has a genuine $`s_{45}=M`$ pole for generic data. Here are details connecting this statement to physical kinematics. On the joint massive locus put $`S=s_{12}`$, so $`s_{35}=S-2M`$. The Gram matrix of 3,4,5 has nonzero determinant proportional to $`M^2(S-2M)`$. Over complex $S\ne2M$ these triples form one orbit per $S$ under proper complex Lorentz transformations (extend a frame with the choice of normal fixing the determinant). For $S\ne0$ the split of the total into two null momenta is a connected complex quadric, since the difference vector is orthogonal to the total and has squared length $-S$. The chosen generic split at zero is a smooth limiting point by the independence of the two null constraints. Thus the nonzero meromorphic coefficient continues to the component containing physical $1+2\to3+4+5$ with $`S>2M`$. Real open subsets there are uniqueness sets, using local spin frames. It cannot vanish throughout such a subset.

Fix generic production data $1+2\to K+5$ with $K^2=M$, $`K=p_3+p_4`$. In the rest frame of $K$, let $\theta$ be the angle between 4 and 5. Then

$$
s_{45}=\tfrac12(S-M)(1-\cos\theta).
$$

For $`S>2M`$ the forced pole lies at an interior real angle. We may choose an azimuth and data giving a nonzero coefficient, away from other poles.

## 2. The two-gluon couplings decrease geometrically

Normalize partial waves so that the spin-$`J`$ vertex for the pair $3^+,4^+$ along $\mathbf n$ is $`D^J(R_{\mathbf n})|J,0\rangle\otimes G_J`$, with $`G_J`$ a vector in multiplicity space. Equal helicities give magnetic index zero. Use a common on-shell normalization for every sewing, absorbing spin-independent factors. The positive elastic residue for this pair is then

$$
F(x)=\sum_J\|G_J\|^2 P_J(x).
$$

This follows by taking the inner product of two such vertices. In the helicity frame the four-point multiplier is a constant in angle, proportional to $M^2$. The residue in §1 is rational and regular on $`[-1,1]`$. Indeed $`t,u\in[-M,0]`$, the apparent $-1$ poles cancel against numerator zeros, and at either zero endpoint the opposite invariant is $-M$, providing a simple zero that cancels the massless denominator. This includes $M=1$.

For some $`\rho>1`$ the function is analytic on the closed Bernstein ellipse of parameter $\rho$. Expanding $`F((z+z^{-1})/2)`$ on the bounding circles gives degree $J-1$ polynomial approximation with uniform error $`O(\rho^{-J})`$. Legendre projection annihilates the polynomial, so

$$
\|G_J\|^2\le C(2J+1)\rho^{-J}.
$$

Here we use the actual four-point partial-wave weights of the prescribed amplitude. No independent high-spin cancellation between negative and positive norms is available.

## 3. A tree-level bound on production

Let $`B_J`$ denote the full spin and multiplicity vector produced in $`1+2\to X_J+5`$ at the chosen data. It is independent of the decay direction of $K$. Sew this process to its conjugate, rotating the latter's three external momenta and states by $R$ in the rest frame of $K$. This is a physical six-point $3\to3$ pole. In future-directed notation the incoming momenta are $`p_1,p_2,Rp_5`$ and the outgoing momenta are $`p_5,Rp_1,Rp_2`$. Their difference vanishes because $RK=K$. Transport helicity phases by the rotation. The spin terms of the residue are

$$
f_J(R)=\langle B_J,(D^J(R)\otimes 1)B_J\rangle,\qquad
f_J(I)=\|B_J\|^2.
$$

For generic production data almost every rotation is regular. Within one triple all proper pair invariants avoid poles. For mixed subsets with a nonempty proper part of each triple the invariant depends on a dot product of two nonzero spatial vectors, one rotated. Complements cover the remaining cases. Thus other pole sets have measure zero. The identity may be singular.

We prove $`\limsup_J\|B_J\|^{1/J}\le1`$. Choose a rotation axis for which almost every angle is regular and the spin sum converges there, using the axis-angle integration formula. Along this circle $`f_J`$ is trigonometric of degree at most $J$. For every small $`\delta>0`$ there is a set of length at least $2\pi-\delta$ on which all $`|f_J|`$ are bounded by one constant $`C_\delta\ge1`$. Indeed the pointwise supremum is finite almost everywhere.

For clarity, put $`p(z)=z^J f_J(\arg z)`$ on the unit circle and extend as a polynomial of degree at most $2J$. Put $`L=\max|p|`$ on the circle. If $`L>C_\delta`$, then for $`0<r<1`$

$$
r^{2J}L\le\max_{|z|=r}|p(z)|\le C_\delta^{1-w}L^w,\qquad
w=\frac{1+r}{1-r}\frac{\delta}{2\pi}<1
$$

when $r=1-\sqrt\delta$ and $\delta$ is small. The first inequality is the exterior maximum principle for $`p(z)/z^{2J}`$, the second is the Poisson bound for $`\log|p|`$ using the exceptional arc measure. Thus $`L\le C_\delta\exp(\eta_\delta J)`$ with $`\eta_\delta=-2\log r/(1-w)\to0`$. Since $`L=f_J(I)`$ by unitarity, this proves the assertion.

The same estimate of exponential rate holds if the spin sums converge only as distributions on **regular rotation patches**. Take a compact subset of the regular part of a generic circle of length at least $2\pi-\delta$. Convergence bounds the individual distributions by a common finite-order test-function seminorm on a fixed compact neighborhood in the regular locus (uniform boundedness). Convolve on the right with a smooth radial unit-mass bump of radius $`c/(J+1)`$. By Schur's lemma this multiplies $`f_J`$ by a scalar within $1/2$ of one for sufficiently small $c$, since the operator norm of a unit rotation generator is at most $J$. At every point of any compact regular set the convolution is polynomially bounded in $J$ by its local distribution estimate, since a unit-mass scaled bump on the three-dimensional group has derivatives of order $k$ bounded by $`O((J+1)^{3+k})`$. Hence so is $`f_J`$ there. The circle argument now gives the result by first taking $`J`$-th roots at fixed compact set and then taking $\delta$ to zero.

## 4. Contradiction

The five-point residue on the $K$ pole is the sum of contractions of $`B_J`$ with the vertices in §2. Each term has modulus at most $`\|B_J\|\,\|G_J\|`$. By §§2–3 this is summable uniformly in the real decay direction. The residue is bounded even on approach to the interior angular pole of §1. A meromorphic function with the compulsory nonzero coefficient there cannot have that property.

Consequently no choice of nested harmonic sums can yield the stated physical tree sewing. The argument does not exclude a purely formal prescription with no such pole expansion. The limit $q\to\infty$ loses the last level used in §1.

**Related work.** Our [earlier scalar argument for PC-3385](https://github.com/OpenRSI-Foundation/physics-commons/issues/1689) used a finite inclusive unitarity cut. The rotated six-point tree estimate above replaces that input, and the color and helicity projection deals directly with the supersymmetric gauge problem.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
