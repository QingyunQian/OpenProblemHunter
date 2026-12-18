# A state-only moment functional for all finite POVMs

I take the analytical characterization option. The answer is a scalar function of the input state given by definite integrals of finite matrix functions, with an explicit uniform convergence rate. No measurement family, channel, hidden ensemble or optimizing distribution is a parameter of the formula. Its zero set includes the entire unsteerable boundary. I also bound the number of settings sufficient to detect any specified positive separation. This does **not** claim an algorithm for testing equality of arbitrary computable reals in finite time.

## Formula

Put $a=\dim A$, $b=\dim B$, $m=a^2$, $D=mb^2$. Integrate a tuple $T=(T_1,\ldots,T_m)$ over the product of $m$ Hermitian operator-norm unit balls on Bob, using normalized Lebesgue measure. Define the finite matrix function
$$
 C_i=\mathrm{Tr}_B[\rho(I\otimes T_i)],\qquad
 f_\rho(T)=\min\{\mathrm{Tr}Y:\ Y=Y^\dagger,\ Y\ge C_i\ (1\le i\le m)\}.
$$
This one SDP has order $a$ independent of moment index. Equivalently use the least real root value satisfying the indicated principal-minor inequalities after real quantifier elimination. For $s$ independent integration variables define
$$
 B_s=\max_{i_1,\ldots,i_s\le m}
 \lambda_{\max}\left(\frac1s\sum_{j=1}^s T^j_{i_j}\right),
 \quad
 G_s=\left[\frac1s\sum_j f_\rho(T^j)-B_s\right]_+,\quad
 R_s=\left(\int G_s^{s^2}\right)^{1/s^2}.
$$
The outcome indices start at one. These are ordinary compact integrals, including for singular marginals. Define
$$
 R(\rho)=R_1+\sum_{k=0}^\infty(R_{2^{k+1}}-R_{2^k}).
$$
Then **Alice cannot steer Bob iff $R(\rho)=0$**. The series converges absolutely and uniformly. For every $s\ge1$,
$$
 0\le R-R_s\le
 \sqrt{\frac{2\log(2(1+2s)^{2b})}{s}}+
 \frac4s+\frac2s+\frac{2D\log(2s)}s . \tag{1}
$$
One can cap the error by two. Thus a single equality replaces the all-measurements condition, with no unresolved visibility band in the analytical formula. A term needs neither a polyhedral approximation to state space nor the solution of a joint hidden-state problem. The dimension and exponents make high orders expensive.

## Derivation

First, $m$ outcomes suffice per setting. More than $a^2$ nonzero effects have a real linear dependence. Perturb their individual positive multipliers in the two opposite directions along this dependence until one vanishes in each direction, preserving the sum. Decompose the original as a convex combination and iterate. A finite family of the resulting small measurements can be simulated with one ensemble by hypothesis, then mixed and relabeled locally. Pad by zeros.

Let $\mu$ be a probability measure on Bob's pure states $z$ (unit vectors with phases allowed). For one setting the achievable tuples of hidden subnormalized states are the compact convex set obtained by splitting $\mu$ among $m$ outcomes. Compactness follows by considering measures on the product with a finite label and fixing the first marginal. Its support function at $T$ is
$$
 \int h_T(z)d\mu,\qquad h_T(z)=\max_i z^\dagger T_i z,
$$
by assigning each $z$ a maximizing label. A common ensemble for every finite family is equivalent to existence of one measure working for every setting. Indeed the feasible measure sets are closed by the same compact projection, and have the finite intersection property. Mixed hidden states can be refined into pure states. Conversely for a finite list any such measure can be made finite by splitting over deterministic answer strings and averaging the states for each string.

The maximum support value of the quantum tuples for a single setting is $f_\rho(T)$ by SDP duality, since the primal maximizes $\sum_i\mathrm{Tr}(M_i C_i)$ over a POVM and admits the strictly positive uniform choice. Separating compact convex sets, and scaling tests into the balls, gives the intermediate value
$$
 v=\min_\mu\max_T[f_\rho(T)-\int h_T\,d\mu]\ge0.
$$
Zero is equivalent to unsteerability, including the marginal constraint, which follows by taking all $T_i$ equal with both signs. Zero tests ensure nonnegativity. To remove this optimization, randomize $T$ with a law $\nu$. Both measure spaces are compact convex and the payoff continuous bilinear in the laws, so minimax gives
$$
 v=\max_\nu\left[\int f_\rho\,d\nu-\max_z\int h_T(z)d\nu\right].
$$
For a uniform empirical measure on $s$ tuples the second term is precisely $B_s$, since the maximizations over the finite string and the vector commute.

## Uniform removal of both optimizations

Let $M_s=\max G_s$. Then $M_s\le v$. Sample $s$ independent tuples from an optimal $\nu$. An Euclidean $1/s$-net of the complex unit sphere has at most $(1+2s)^{2b}$ points by volume packing. At each point the empirical average of $h_T\in[-1,1]$ minus its mean has exponential moment at parameter $t$ at most $\exp(t^2/(2s))$ by Hoeffding's lemma. Bounding the exponential of the maximum by the sum and optimizing $t$ bounds the expected maximum deviation on the net by the square root in (1). Both empirical and population functions are 2-Lipschitz in $z$, so moving off the net costs at most $4/s$. The empirical first term is unbiased. Taking expectations proves
$$
 v-M_s\le \sqrt{2\log(2(1+2s)^{2b})/s}+4/s .
$$
In particular if the right side is below $v$, some $s$ settings suffice. Take the individual optimizing POVMs in the primal SDPs. Their average score exceeds the best hidden value $B_s$.

Both $f_\rho$ and the classical maximum are 1-Lipschitz for the largest component operator-norm perturbation. For the former use the primal and $\sum_i\mathrm{Tr}\,\sigma_i=1$. Contract the whole integration domain toward a maximizing point by factor $1/(2s)$. Its relative volume is $(2s)^{-sD}$ and each point is within $1/s$ of that maximizer. Thus
$$
 (M_s-2/s)_+(2s)^{-D/s}\le R_s\le M_s.
$$
Using $M_s\le2$ proves (1) with $v$ in place of $R$. The error is summable on dyadic indices, proving absolute convergence and $R=v$. This bypasses possible measure-zero optimal witnesses. All finite integrands are explicit continuous semialgebraic functions for algebraic input, and computable by integration on a box using the displayed Lipschitz estimate and the null boundary of the norm balls.

## Checks and robustness

$R$ is convex and 1-Lipschitz in trace norm since each payoff operator $\sum M_i\otimes T_i$ lies between $-I$ and $I$. A product mixture gives $R=0$ by sampling Bob's factor and using Alice's Born response. For the two-qubit isotropic mixture of $|\Phi^+\rangle$ with white noise at visibility $u$, use the two tuples $(X,-X,X,-X)$ and $(Z,-Z,Z,-Z)$. Their classical value is $1/\sqrt2$ by anticommutation, whereas each quantum score is at least $u$. Hence $R\ge(u-1/\sqrt2)_+$. This sanity check is not asserted to be the exact isotropic threshold. The characterization applies without symmetry.
