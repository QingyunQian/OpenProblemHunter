# What a first separation of Coulomb potentials must look like

We give a necessary condition for any counterexample to [PC-90558](https://github.com/OpenRSI-Foundation/physics-commons/issues/4117) and a global uniqueness theorem for a class of contrasts that includes arbitrary smooth high-frequency remainders of small relative **amplitude**. The restriction is on the potential pair. We require no density floor, time Taylor expansion or bound on a response kernel.

Write $`w=u_1-u_2`$, and suppose the densities coincide. Let $`t_0`$ be the infimum of times at which $w$ is nonzero. Consider any sequence $`t_j\downarrow t_0`$ with

$$
 a_j=\|w(t_j)\|_\infty>0,\qquad
 \int_{t_0}^{t_j}\|w(s)\|_\infty\,ds=o(a_j).
$$

Running maxima approaching onset supply such sequences if the contrast starts continuously from zero. If it starts nonzero, take any sequence approaching zero. Then **every weak-star limit in $L^\infty$ of $`w(t_j)/a_j`$ is constant on each connected component of $`\{\rho(t_0)>0\}`$**. In particular it vanishes on each component reaching outside the common compact support. Section 3 gives an input-only class excluding separation at any time, including flat onset.

The distinction from time-series and response methods is discussed in [Ruggenthaler, Penz and van Leeuwen](https://arxiv.org/abs/1412.7052). [Lauritsen, Lewin and Oldenburg](https://arxiv.org/abs/2609.08983) treat a periodic domain with spatial analyticity. Here we keep the interacting molecular Hamiltonian on the whole space.

## 1. Testing the acceleration without differentiating the contrast in the estimate

Use any real $`g\in C_c^\infty(\mathbb R^3)`$ with $`\nabla g(R_A)=0`$ at all nuclei. Write $`G=\sum_i g(x_i)`$ and

$$
 Q=\sum_i\left(\nabla g(x_i)\cdot\nabla_i+\tfrac12\Delta g(x_i)\right).
$$

This is skew symmetric and $`[H_j,G]=-Q`$. Hardy's inequality in a particle or relative coordinate gives infinitesimal Laplacian boundedness of the Coulomb terms, so $`D(H_0)=H^2`$ with equivalent graph norm. Smooth compactly supported time-dependent multiplication preserves this domain and is continuous in its operator norm there. Duhamel iteration with the free $`H_0`$ group in its graph norm gives $`\Psi_j\in C H^2\cap C^1 L^2`$ on the compact time interval.

The acceleration of $\langle G\rangle$ is the form of $`[H_j,Q]`$. Indeed its first derivative is the expectation of $-iQ$ and in the next difference quotient skew symmetry moves $Q$ off the differentiated vector. Put $`B_g=[H_0,Q]`$. This form is represented by a symmetric operator $H^2\to L^2$. The kinetic commutator has order at most two with bounded coefficients. The nuclear derivative is at worst a constant times $`|x_i-R_A|^{-1}`$ since $\nabla g$ vanishes at the nucleus. For a pair the derivative contains $`\nabla g(x_i)-\nabla g(x_j)`$ and is bounded by a constant times $`|x_i-x_j|^{-1}`$. Hardy controls both. These identities follow first on smooth test vectors by distributional differentiation of the locally integrable Coulomb potential, then by $H^2$ approximation. The external commutator is multiplication by $`-\sum_i\nabla g(x_i)\cdot\nabla u_j(t,x_i)`$.

Equality of the density histories thus gives

$$
 \left|\int \rho(t)\nabla g\cdot\nabla w(t)\right|
 \le(\|B_g\Psi_1(t)\|_2+\|B_g\Psi_2(t)\|_2)
 \|\Psi_1(t)-\Psi_2(t)\|_2
 \le C_g\int_{t_0}^t\|w(s)\|_\infty ds. \tag{1}
$$

The last step uses unitary variation of constants, the bound $`N\|w\|_\infty`$ and identical states at onset. Crucially the spatial derivatives of $w$ on the left can all be put on $\rho\nabla g$.

## 2. Rigidity of limiting profiles

The density is continuous in time into $`H^2(\mathbb R^3)\cap W^{1,1}(\mathbb R^3)`$. Indeed, view the state as an $H^2$ function of one variable in $\mathbb R^3$ with values in the Hilbert space of the other variables and spins. Its squared norm has this regularity by the product rule, $H^2\subset L^\infty$ and the $L^4$ bound for first derivatives by interpolation. Cauchy–Schwarz gives the $L^1$ claims as well as $`\int_{\rho>0}|\nabla\rho|^2/\rho<\infty`$. Sum over particles.

Let $`n=\rho(t_0)`$ and $v$ be a weak-star limit along a subsequence. Integrating (1) by parts and dividing by $`a_j`$ yields $`\int v\,\operatorname{div}(n\nabla g)=0`$. This holds for **all** smooth compactly supported tests: first cut them off in balls of radius $\varepsilon$ around the nuclei. The $L^1$ errors from second cutoff derivatives are $`O(\varepsilon)`$ by boundedness of $n$, and those from first derivatives against $\nabla n$ are $`O(\varepsilon^{1/2})`$ by Cauchy–Schwarz.

Thus $`\Delta(nv)=\operatorname{div}(v\nabla n)`$ in distributions. It follows that $nv\in H^1$ by Fourier transform since both $nv$ and $v\nabla n$ are in $L^2$. On $`\Omega=\{n>0\}`$ we have $`v\in H^1_{\rm loc}`$ by division and boundedness, and $`\operatorname{div}(n\nabla v)=0`$ weakly. Take a smooth function $\chi$ zero below one and one above two, valued in $`[0,1]`$. Test with $`v\chi(n/\varepsilon)^2`$, including a fixed spatial cutoff equal to one near the common support of $v$. The test is supported compactly in $\Omega$ after cutoff and allowed by approximation. The derivative of the spatial cutoff makes no contribution. Cauchy–Schwarz gives

$$
 \int n\chi(n/\varepsilon)^2|\nabla v|^2
 \le C\int_{\varepsilon\le n\le 2\varepsilon}\frac{|\nabla n|^2}{n}\longrightarrow0 .
$$

Hence $v$ is constant on every component as claimed. No assumption about the topology of the zero set was used.

## 3. A global uniqueness class with no spatial derivative restriction on the remainder

Here is a sufficient condition defined before solving either evolution. Set $`Z=\sum_A Z_A`$, $`M=\max_j\sup_t\|u_j(t)\|_\infty`$ and $`M'=\max_j\sup_t\|\partial_tu_j(t)\|_\infty`$. With $`E_0`$ the initial ground energy, define

$$
 K=2\sqrt{E_0+N(2M+TM')+4NZ^2}.
$$

The full configuration gradient norm never exceeds $K$. Indeed the energy derivative is the expectation of the explicit time derivative, so $`\langle H_0\rangle\le E_0+N(2M+TM')`$. The energy identity follows by difference quotients using graph continuity. Hardy gives nuclear attraction of magnitude at most $`2Z\sqrt N\|\nabla\Psi\|_2`$, and completing the square proves the bound.

Choose a ball of radius $R$ so large that the initial mass inside radius $R/2$ exceeds $3N/4$ and $`3T\sqrt N K/R<N/4`$. The mass inside the ball remains at least $N/2$, by testing the continuity equation against a cutoff equal to one on the half ball, zero outside the ball with gradient at most $3/R$ and using Cauchy–Schwarz on the currents.

Choose any linearly independent finite family $`g_i`$ of the admissible probes in Section 1 supported in the closed ball and real analytic inside. For example take independent polynomials times

$$
 1_{\{|x|<R\}}e^{-1/(R^2-|x|^2)}\prod_A|x-R_A|^2
$$

with value zero outside. For a real unit coefficient vector $e$ put $`g_e=\sum e_i g_i`$. There is a **uniform** $`m>0`$ with $`\int\rho(t)|\nabla g_e|^2\ge m`$. To see this, $`\|\rho\|_3\le C_S K^2`$ by the three-dimensional Sobolev inequality for $\sqrt\rho$ and the gradient inequality. Every $`g_e`$ is nonconstant inside the ball by independence and the zero boundary values. Its critical set has measure zero by real analyticity. Thus for some $`\kappa>0`$ the sets inside the ball where $`|\nabla g_e|\le\kappa`$ have volume so small that $`C_S K^2`$ times their volume to power $2/3$ is below $N/4$, uniformly over $e$. Otherwise take a convergent subsequence of unit vectors and use uniform gradient convergence and the measure-zero statement. We can take $m=\kappa^2 N/4$.

Let $`D=\sup_e(N\|\Delta g_e\|_\infty+2\sqrt N K\|\nabla g_e\|_\infty)`$. Assume at every time

$$
 w(t)=\sum_i a_i(t)g_i+r(t),\qquad
 \|r(t)\|_\infty\le \frac{m}{2D}|a(t)|.
$$

Then equality of densities forces $w=0$ on the entire interval. Indeed at $a\ne0$ take $`e=a/|a|`$ and apply (1) with the test frozen at that time. The constants are uniform by finite dimensionality. The remainder contributes at most $`D\|r\|_\infty`$ after integration by parts since $`\|\nabla\rho\|_1\le2\sqrt N K`$. Consequently $`(m/2)|a(t)|\le C\int_{t_0}^t\|w\|_\infty`$, and $`\|w(t)\|_\infty\le C'|a(t)|`$. Gronwall proves the assertion, including the times when $a=0$.

This permits a common background of arbitrary shape within the stated input bounds. The contrast may be flat in time and the spatial frequencies of its small-amplitude remainder need no cap. Outside this class, a normalized contrast can for instance oscillate weak-star to zero. The limiting-profile theorem does not exclude that possibility, so general injectivity remains open.

`python3 check.py` checks the differential commutator in one coordinate and elementary constants. The continuum estimates are analytic.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
