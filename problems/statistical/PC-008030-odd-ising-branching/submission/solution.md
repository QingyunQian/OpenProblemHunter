# PC-8030 · The sharp branching obstruction for Ising spin glasses with odd interactions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Sharp overlap-gap obstruction at the extended Parisi threshold for Ising spin glasses with odd interactions](https://openrsi.foundation/openrsi-physics/commons/p/PC-008030/)

**Full solution**

Without an evenness assumption or any attainment hypothesis, the probability that an overlap-concentrated algorithm reaches $\mathrm{ALG}_\xi+\varepsilon$ per spin tends to zero. A common vector perturbation enforces a positive semidefinite cross overlap $0\preceq R\preceq Q$. At the self-overlap $Q$ the summed tangent remainder controls a weighted square by Schur products. Shifting to the cascade tangent costs a quadratic mesh error that vanishes after averaging over the genealogy.

The algorithm class uses the Huang–Sellke correlation and overlap-concentration convention. The proof covers finite mixtures, Ising outputs for finite endpoint derivative, and the regular tensor mixtures for soft outputs. It establishes the obstruction, independently of achievability or optimizer existence. A separate preprint by Demin (Zenodo 25771199) covers prediction and several algorithm classes. The final section distinguishes its conclusions from this geometric branching bound.

## Theorem

For Ising outputs, the sharp Huang–Sellke obstruction holds **without any evenness hypothesis**. Let $H_N$ be centered Gaussian on $\{\pm1\}^N$ with covariance $N\xi(R(\sigma,\tau))$, where $R$ is the normalized inner product and $\xi(x)=\sum_{p\ge1}c_p^2 x^p$. Use finite mixtures or the usual regularity of the extended Parisi problem (in fact $\xi'(1)<\infty$ suffices). A constant term only adds a common Gaussian of order $\sqrt N$. For each $\varepsilon>0$ a sequence of overlap-concentrated algorithms has
$$
\Pr\{ H_N(A_N)/N\ge {\rm ALG}_\xi+\varepsilon\}\longrightarrow0.
$$
Concentration here is uniform over correlations in $[0,1]$ as in [Huang–Sellke, (2.1)](https://arxiv.org/pdf/2110.07847). The proof also gives the constrained branching bound itself. This is an upper bound and requires no attainment.

For precision, the concentration assumption for deterministic algorithms is that for every $\lambda>0$ the supremum over $p\in[0,1]$ of the probability of an overlap deviation greater than $\lambda$ from its mean tends to zero. A pair at parameter $p$ uses two standard Gaussian input arrays with covariance $p$ between corresponding coordinates and zero between distinct coordinates. This convention applies also to the random linear coordinates of a centered mixture. An alternative with a shared linear field is explained in §6.

The new part is a replacement for the scalar tangent inequality in their Lemma 4.2. A vector perturbation makes the limiting cross overlap $R$ symmetric positive semidefinite and below the self-overlap $Q$ in matrix order. The tangent remainder summed at **$Q$ itself** then pays for the error from moving the tangent to the cascade overlap. The latter cost is quadratic in the mesh after weighting by the cascade. Positivity of individual off-diagonal overlaps is neither assumed nor needed.

## 1. A matrix estimate

Use $\preceq$ for positive semidefinite order and $\circ$ for entrywise product. For now $\xi$ is a polynomial. Let $P,Q$ be positive semidefinite matrices with entries in $[0,1]$, and $0\preceq R\preceq Q$. For $0\le Y_{ij}\le Q_{ij}$ put
$$
C(x,y)=\xi(x)-\xi(y)-(x-y)\xi'(y).
$$
There is a finite constant $B_\xi$ such that
$$
\sum_{ij}P_{ij}C(R_{ij},Y_{ij})
\ \ge\ -B_\xi\sum_{ij}P_{ij}(Q_{ij}-Y_{ij})^2. \tag{1}
$$
For a monomial $x^p$, $p\ge2$, set $D=Q-R$. The sum at $Y=Q$ equals
$$
p(p-1)\int_0^1(1-s)
\langle P\circ D^{\circ 2}, ((1-s)Q+sR)^{\circ(p-2)}\rangle_F\,ds.
$$
Use the all-ones matrix for the zeroth power. In the Schur expansion all terms pair positive semidefinite matrices, including for odd $p$. Keeping the pure $Q$ term gives the lower bound $(p-1)\sum P_{ij}Q_{ij}^{p-2}D_{ij}^2$. Moving the tangent adds $C(Q,Y)$ entrywise and $-D_{ij}p(Q_{ij}^{p-1}-Y_{ij}^{p-1})$. The former is nonnegative, the latter bounded below by $-p(p-1)|D_{ij}|Q_{ij}^{p-2}(Q_{ij}-Y_{ij})$. Completing the square proves (1) with $B_\xi=\sum_{p\ge2} c_p^2p^2(p-1)/4$. The linear part vanishes.

## 2. The tree and the scalar target

For a positive step function $\gamma$ on $[0,1)$, write $\Phi_\gamma$ for the scalar backward recursion from $|x|$ at 1. On a constant interval $[l,r)$ replace the function $f$ at the right end by
$$
T_{\gamma,v}f(x)=\gamma^{-1}\log\mathbb E\exp(\gamma f(x+\sqrt v Z)),\qquad
v=\xi'(r)-\xi'(l),\quad Z\sim N(0,1).
$$
At zero parameter use expectation. Then
$$
{\rm ALG}_\xi=\inf_\gamma\mathcal P_\xi(\gamma),\qquad
\mathcal P_\xi(\gamma)=\mathbb E\Phi_\gamma(0,\sqrt{\xi'(0)}Z)
-\tfrac12\int_0^1 q\xi''(q)\gamma(q)\,dq.
$$
This is the extended functional, with no monotonicity requirement. Positive bounded steps suffice by weighted $L^1(\xi''dq)$ approximation. For clarity, the recursion is sup-norm nonexpansive and preserves the Lipschitz constant 1. Differentiating a single step in its parameter and using Gaussian log-Sobolev on the exponential gives derivative between 0 and $v/2$ for a 1-Lipschitz terminal function. Refining to common steps proves the asserted continuity, equivalently the usual continuous extension of the Parisi PDE.

Fix such a trial $\gamma$, with $0<b\le\gamma\le B$, and $\beta>B$. Fix $m\in[-1,1]^N$, $q_0=R(m,m)<1$. Take a grid $q_0<q_1<\dots<q_D=1$ of spacing $\delta$ except possibly the last shorter interval. Replace $\gamma$ on $[q_0,1)$ by its left-endpoint samples, keeping the name $\gamma$. The error in $\mathcal P$ tends to zero uniformly in $q_0$, since the original function has finitely many jumps. Use a regular tree of depth $D$ and branching $k$, $K=k^D$ leaves. For leaves $u,v$ let $u\wedge v$ be their common prefix length. Write
$$
Q_{uv}=q_{u\wedge v},\quad P_{uv}=p_{u\wedge v},\qquad
0=p_0\le p_1\le\dots\le p_D=1.
$$
Both matrices are positive semidefinite by decomposition into nonnegative sums of common-prefix indicators. Take $p_1\ge\delta$ (when $D=1$ use $p_1=1$). Put $M_j=P\circ 1_{\{Q>q_j\}}$ and denote its row sum by $\kappa_j$, $0\le j<D$. These matrices are positive semidefinite with diagonal one, and
$$
\delta k^{D-j-1}\le\kappa_j\le k^{D-j-1}.
$$
Choose $k$ large enough that $\kappa_j/\kappa_{j+1}\ge\max(2,2B/b)$ wherever applicable. Then
$$
z_j=\gamma(q_j)/(\beta\kappa_j)
$$
are strictly increasing in $(0,1)$. The tree size is bounded independently of $m,N,P$ for fixed $\delta,\beta,\gamma$.

Take copies $H^u$ of the Hamiltonian with Gaussian disorder covariance $P_{uv}$ between leaves. Constrain the leaf tuples $\sigma$ to
$$
|R(\sigma^u,\sigma^v)-Q_{uv}|\le\eta,\qquad
|R(\sigma^u,m)-q_0|\le\eta. \tag{2}
$$
We shall bound the expected maximum of $\sum_u H^u(\sigma^u)$ over this set, divided by $NK$, by
$$
\mathcal P_\xi(\gamma)+\log(2)/\beta+O_\xi(B\delta)+o(1). \tag{3}
$$
Here $o(1)$ vanishes along arbitrary sequences $N\to\infty,\ \eta\to0$ with the other bounds fixed, allowing varying $m,P,q_0$. Empty sets need no bound. This sequential formulation also gives uniform bounds with sufficiently small fixed tolerance by contradiction.

## 3. Interpolation and the overlap law

Use an independent finite-depth Ruelle probability cascade with parameters $z_0,\ldots,z_{D-1}$ and normalized weights $v_\alpha$ indexed by $\mathbb N^D$. For two cascade leaves write $s=q_{\alpha\wedge\alpha'}$. With $\theta(q)=(q-q_0)\xi'(q)-\xi(q)+\xi(q_0)$ use independent Gaussian processes $g_{ui}(\alpha)$ and $d_{ui}(\alpha)$ with independent site indices and respective covariances
$$
P_{uv}\xi'(\min(s,Q_{uv})),\qquad P_{uv}\theta(\min(s,Q_{uv})).
$$
For example the first process has a common root of covariance $P\xi'(q_0)$ and independent increments at each vertex of depth $j+1$ of covariance $M_j[\xi'(q_{j+1})-\xi'(q_j)]$. The second uses the same rule with $\theta$, whose derivative on the interval is $(q-q_0)\xi''(q)\ge0$.

Let $J=\int_0^1\gamma(q)\xi''(q)dq$. Define $\varphi_N(t)$ as $1/N$ times the expected log of the sum, over (2) and cascade leaves with weights $v_\alpha$, of exponentials of
$$
\beta\sqrt t\left[\sum_u H^u(\sigma^u)+\sum_{u,i}d_{ui}(\alpha)\right]
+\beta\sqrt{1-t}\sum_{u,i}g_{ui}(\alpha)(\sigma_i^u-m_i)
+\beta J\sum_{u,i}m_i(\sigma_i^u-m_i)
+ h_N(\sigma). \tag{4}
$$
Here $h_N$ is an independent generic perturbation of vector spins, **common to every cascade leaf**, specified below. Its contribution at either endpoint is $o(1)$ in $\varphi_N$.

We use two facts about the cascade. Conditional on all randomness common to its leaves, tilting the weights by the partition function of the spins at each leaf preserves the averaged prefix probabilities. Thus under the tilted law
$$
\mathbb E\langle 1_{\{s=q_j\}}\rangle=z_j-z_{j-1}\quad(j<D),\qquad
\mathbb E\langle 1_{\{s=1\}}\rangle=1-z_{D-1},\quad z_{-1}=0. \tag{5}
$$
The expected log sum is computed recursively from the leaf log partition function by applying $z_j^{-1}\log\mathbb E_j\exp(z_j\,\cdot)$ to each level's independent mark, from bottom to top. Indeed at depth $j+1$ the Poisson points of intensity $z_j x^{-1-z_j}dx$ multiplied by positive independent marks $W$ become points with common scale $(\mathbb E W^{z_j})^{1/z_j}$, with attached marks biased by $W^{z_j}$. Applying this first conditional on each parent and then upward rescales the unnormalized total by the exponential of the recursion in distribution. The remaining normalized weighted genealogy has its original law. In the unmarked cascade the probability of sharing the first $j+1$ coordinates is $1-z_j$ (the Poisson–Dirichlet second moment, also obtained by two derivatives of the stable Laplace transform). These are the standard cascade identities used in [Huang–Sellke, §4](https://arxiv.org/pdf/2110.07847).

### Why matrix positivity applies under this tilt

For each fixed $t$, in the limit the cross-overlap matrix of two sampled tuples satisfies
$$
0\preceq R=(R(\sigma_1^u,\sigma_2^v))_{uv}\preceq Q. \tag{6}
$$
This is a statement about subsequential limits of the perturbed, disorder-averaged laws. Here and below one can pass to subsequences with fixed $D,K$ and convergent $Q,P,z$. Grid points can coalesce at the endpoint. The parameters $z_j$ remain separated and bounded away from 0 and 1 for fixed tree bounds.

For details, use [Panchenko, Theorems 3 and 4, (75)–(89)](https://arxiv.org/pdf/1512.04441). We spell out how its array hypothesis is obtained since applying positivity to an arbitrary unperturbed pair would be invalid. Take
$$
h_N=N^{3/8}\sum_{\ell\ge1} a_\ell x_\ell H_\ell(\sigma),
\quad
C_\ell(R)=\prod_{j=1}^m \big(\lambda_j^\top R^{\circ p}\lambda_j\big)^{n_j}
$$
where the independent centered Gaussian $H_\ell$ have covariances $C_\ell$ over all positive integer parameters and rational $\lambda_j\in[-1,1]^K$. The $x_\ell$ are independent uniform $[1,2]$, included in the outer average. The covariances are Gram kernels by tensor products. Positive $a_\ell$ decrease sufficiently quickly that the total variance before the $N^{3/8}$ factor is uniformly bounded, also if any one $x_\ell$ ranges over $[0,3]$. The expected uniform magnitude of $h_N$ is $O_K(N^{7/8})$ by the finite spin count.

With the parameters $x$ fixed the log partition function before dividing by $N$ has expected absolute deviation $O_K(\sqrt N)$ uniformly in $t$. Indeed conditional on the weights it is Gaussian Lipschitz with this constant. For fluctuations of the weights one may also condition on the common Gaussian marks instead. By the Poisson scaling recursion above, both the logarithm of the tilted unnormalized mass after subtracting the recursion and the logarithm of the original mass have the fixed unmarked log-mass distribution. It has bounded second moment for these cascade parameters by the positive stable law at the root (its Laplace transform is $\exp(-c t^{z_0})$ with scale bounded on compact subsets of strictly separated parameters). The conditional mean over cascade randomness is the recursion, itself Lipschitz of order $\sqrt N$ in the common marks by the sup-norm contraction of each step. These latter two bounds suffice for the deviation assertion.

For a fixed $\ell$ set $s_N=a_\ell N^{3/8}$. The second derivative of the log partition in $x_\ell$ is $s_N^2$ times the thermal variance of $H_\ell$. Its expected first derivative is $O_\ell(s_N^2)$ by Gaussian integration by parts. Integrating the variance over $[1,2]$ therefore bounds its mean by $O_\ell(1)$. Convexity, bounding the first derivative by the forward and backward differences of step $h$, gives integrated expected absolute deviation of the first derivative from its expectation at most $O_\ell(\sqrt N/h+hs_N^2)$. Take $h=N^{-1/8}$ and divide by $s_N^2$. Together these bounds show that the Gibbs and disorder fluctuations of $H_\ell/s_N$ vanish in integrated mean, with disorder means taken at fixed $x$.

Integrating by parts against a bounded continuous test $f$ of the first $n$ replicas now gives, with expectations at fixed $x$ and errors tending to zero in $L^1(dx)$,
$$
n\,\mathbb E\langle f C_\ell(R_{1,n+1})\rangle
=\mathbb E\langle f\rangle\,\mathbb E\langle C_\ell(R_{12})\rangle
+\sum_{j=2}^n\mathbb E\langle f C_\ell(R_{1j})\rangle+o(1).
$$
The two self terms cancel up to $O_\ell(\eta)$ by (2), so no spin modification is needed. For each fixed $t$, extract a further subsequence with errors vanishing for almost every $x$ on a countable dense test family. Any weak array limit there satisfies the identities (86) and hence (88) of Panchenko. His synchronization theorem gives a symmetric positive semidefinite cross block. The two-replica Gram matrix with diagonal blocks $Q$ then gives $R\preceq Q$ by testing $(v,-v)$. Compactness and bounded convergence give (6) for the averaged limiting laws as well. This argument needs no independence between $s$ and $R$.

## 4. The mesh loss

Differentiate (4) by Gaussian integration by parts. Apart from $\beta^2/2$ the derivative is the expected self term minus the independent-replica term, both of the form
$$
\sum_{uv}P_{uv}
\left[C(R_{uv},Y_{uv})+\xi(q_0)
+(R(\sigma_1^u,m)+R(\sigma_2^v,m)-2q_0)\xi'(Y_{uv})\right],
\qquad Y_{uv}=\min(s,Q_{uv}).
$$
This follows by expanding the covariance of $\sigma-m$. The self term uses $s=1$ and its $C$ part tends uniformly to zero by (2). The constant terms cancel and the band errors vanish. For fixed $t$ apply (6) and (1) to any limiting law. This is justified by continuity on compact sets. The derivatives are uniformly bounded for fixed tree and temperature by the same Gaussian identity, so the upper bound integrates by reverse Fatou. We obtain
$$
\varphi_N(1)-\varphi_N(0)\le
\frac{\beta^2 B_\xi}{2}
\sum_{j<D}(z_j-z_{j-1})\sum_{uv}P_{uv}(Q_{uv}-q_j)_+^2 +o(1).
$$
For each row the inner sum is at most
$$
\delta^2\sum_{\ell=j}^{D-1}(2(\ell-j)+1)\kappa_\ell
\le 6\delta^2\kappa_j.
$$
Indeed the successive differences of the squared distance are bounded by $(2(\ell-j)+1)\delta^2$ and the row masses at least halve. Multiplying by $z_j\le B/(\beta\kappa_j)$ and summing over $D\le1+1/\delta$ proves an $O_\xi(B\delta)$ error after division by $\beta K$. This is why taking a finer tree works despite its large leaf count.

## 5. Endpoints

Drop the perturbation with error $o(1)$. At $t=1$ the cascade factors off. Each level's variance for $\sum_{ui}d_{ui}$ is $NK\kappa_j[\theta(q_{j+1})-\theta(q_j)]$. Gaussian log moments yield
$$
\frac{\varphi_N(1)}{\beta K}\ge
\frac{\mathbb E\max_{(2)}\sum_u H^u(\sigma^u)}{NK}
+\tfrac12\int_{q_0}^1(q-q_0)\gamma(q)\xi''(q)\,dq-J\eta-o(1).
\tag{7}
$$

At $t=0$ remove (2) for an upper bound. Site contributions separate in the recursion. At one site with $a=m_i$ the scalar terminal value in energy units is
$\beta^{-1}\log(2\cosh(\beta x))-ax$, with external shift $Ja$. It is bounded above by $|x|-ax+\log(2)/\beta$. Let $\Phi_{a,\gamma}$ denote the scalar recursion with terminal $|x|-ax$. At each level the sum of scalar recursions bounds the vector recursion from above. Indeed the centered Gaussian increments have covariance $v M_j$ with $\operatorname{diag} M_j=1$ and $M_j\preceq \kappa_j I$ by the row sum. Gaussian Hölder ([Chen, Dafnis and Paouris, Theorem 1](https://arxiv.org/abs/1306.2410)) gives
$$
\mathbb E\prod_u f_u(X_u)\le
\prod_u (\mathbb E f_u(X_u)^{\kappa_j})^{1/\kappa_j}.
$$
Use the exponentials of $\beta z_j$ times the current scalar functions. The effective parameter is $\beta z_j\kappa_j=\gamma(q_j)$. The common root then takes expectation with marginal variance $\xi'(q_0)$. This is the same as extending the scalar recursion to 0 with parameter zero below $q_0$ and initial field $Z_0=\sqrt{\xi'(0)}Z$. Increasing that parameter to the original $\gamma$ only raises the value by monotonicity of exponential means.

Completing the Gaussian square in each step gives
$$
\Phi_{a,\gamma}(0,x)=
\Phi_\gamma(0,x-aJ)-ax+a^2J/2 .
$$
With $x=Z_0+Ja$, expectation and averaging over sites give
$$
\frac{\varphi_N(0)}{\beta K}
\le\mathbb E\Phi_\gamma(0,Z_0)-q_0 J/2+\log(2)/\beta+o(1).
$$
Together with (7) this gives (3) since $q_0\ge q$ below the initial level. All choices of the tree can thus be made with a prescribed small error by choosing the trial, then large $\beta$, then small $\delta$, then large branching, all before $N$.

## 6. From the tree to algorithms

Suppose along a subsequence that success at level $\mathrm{ALG}_\xi+\varepsilon$ has probability at least $a>0$. Put $m=\mathbb EA_N$ and let $\chi(p)$ be the mean normalized overlap at Gaussian disorder correlation $p$. Hermite expansion coordinatewise gives a power series with nonnegative coefficients, $\chi(0)=q_0$, $\chi(1)=1$, hence $\chi(p)\le q_0+p(1-q_0)$. If $q_0=1$ the output is constant and cannot have the stated success by a Gaussian tail bound (the extended value is nonnegative, also by the recursion applied to the terminal lower bound $x$). Otherwise choose the above grid with $p_j=\chi^{-1}(q_j)$. This gives $p_1\ge\delta$ when $D>1$. Use trial and discretization errors totaling less than $\varepsilon/2$.

Generate the Gaussian copies by independent increments of variances $p_j-p_{j-1}$ on the tree edges. The probability that every leaf succeeds is at least $a^K$, by conditional independence of children and Jensen's inequality at each level. Concentration gives (2) simultaneously with probability tending to one for some $\eta_N\downarrow0$. The $m$ constraint follows by conditioning the overlap at correlation zero on the first input and using Jensen in $L^1$. Here $K$ is bounded independently of $N$. On the other hand the maximum in (3) divided by $NK$ has Gaussian Lipschitz constant at most $\sqrt{\xi(1)/N}$ by the variance of each sum. It reaches $\mathrm{ALG}_\xi+\varepsilon$ with probability tending to zero, a contradiction.

For a convention with a common random seed, $\chi$ is the seed average of Hermite curves. Use this averaged curve to choose the tree first. Condition on a seed with positive conditional success and vanishing conditional deviations at the finitely many chosen correlations, including zero. Such a seed exists by Markov's inequality and the positive success probability. At correlation zero, conditional expectation over the second disorder gives the band with $m$ the conditional mean for that seed and $|R(m,m)-\chi(0)|=o(1)$. This last error contributes only $o(1)$ in (2)–(7). If the averaged $\chi(0)=1$, the output depends on the seed alone and the Gaussian tail argument applies.

Finally truncate an infinite mixture at degree $M$. The omitted Gaussian field has expected maximum absolute value divided by $N$ at most $\sqrt{2(1+1/N)\log 2\sum_{p>M}c_p^2}$ by the Gaussian union bound, with vanishing fluctuations. The algorithm can still read all input coordinates, generating the same correlated tree, while the objective in (3) uses only the truncation. A fixed positive trial step functional converges under truncation by its finite recursion and $\xi'(1)<\infty$. Taking a near-optimal trial for the original mixture and then sufficiently large $M$ proves the same obstruction. This argument also permits a common random additive constant in the objective when included among correlated input coordinates.

### Shared random linear field

If the Gaussian linear term is held in common as an external field, use the same proof conditional on $h_i=c_1 Z_i$ and use $\xi(x)-c_1^2 x$ in the tree covariances. Include $\beta\sum_{u,i}h_i\sigma_i^u$ at **both** endpoints and throughout the interpolation. At zero the site bound now contains $a h_i+\Phi_{a,\gamma}(0,h_i+Ja)=\Phi_\gamma(0,h_i)-a^2J/2$. Its empirical average has the required scalar term by the law of large numbers, since the step trial is fixed and the grid approximation is uniform in the field argument. The new deterministic external field does not change the Lipschitz bounds. If overlaps concentrate about unconditional means, handle the field as the common seed in the finite correlation selection, also requiring its empirical scalar term to be typical. If concentration is conditional uniformly over correlations for typical fields, first select a typical field with positive conditional success and use its conditional curve. At a constant conditional output the centered random part contributes $o(1)$ per spin in probability and the linear energy is at most the empirical mean of $|h_i|$. This is covered by the extended value because the terminal lower bounds $\pm x$ give $\Phi_\gamma(0,h_i)\ge |h_i|+J/2$ before subtraction of the integral. This also handles the endpoint case $q_0=1$ in the field convention.

The result concerns the Ising hypercube in the question. No approximation algorithm or assertion of a minimizer is used.

## 7. Soft outputs in the Huang–Sellke formulation

For completeness the same bound holds on $[-1,1]^N$ with the standard Gaussian tensor polynomial extension (finite or exponentially summable mixtures as in that formulation). Here $\chi(1)=q_*$ may be less than one. For $q_j\le q_*$ take an inverse as before and above that set $p_j=1$. In a constant curve take $p_j=1$ for every $j\ge1$. Set $p_D=1$ in all cases. With $q_0<1$ the same lower bound on $p_1$ holds. The case $q_0=1$ is as before.

On a successful concentrated tree the leaf outputs $x^u$ have self norms squared divided by $N$ within $o(1)$ of $q_*$ and all other normalized inner products within $o(1)$ of $\min(Q_{uv},q_*)$. All leaves below a prefix where $p_j=1$ have exactly the same soft output. For each site independently draw a depth $J_i\in\{1,\dots,D\}$ with
$$
\Pr(J_i\le j)=(q_j-q_*)_+/(1-q_*).
$$
When $q_*=1$ take depth $D$. For each vertex at this depth draw an independent uniform random number and use it to round each descendant's coordinate to a sign with its original coordinate as mean. For a pair splitting at depth $j$ the rounding decisions are independent if $J_i>j$, while if $J_i\le j$ with positive probability the two rounded signs coincide. This gives mean overlaps $Q_{uv}+o(1)$ and preserves the band means. Site independence gives (2) with rounding probability tending to one, for a suitably slowly vanishing tolerance.

For a fixed finite mixture the part of each tensor polynomial having repeated indices has pointwise variance $O(1)$ uniformly on the cube, by counting at most $\binom p2 N^{p-1}$ index tuples for degree $p$. Its supremum is $o(N)$ with high probability. For example take a mesh $N^{-p-2}$ in each coordinate at degree $p$, use the Gaussian bound at threshold $N^{3/4}$ on $\exp(O_p(N\log N))$ points, and extend by bounding every standard Gaussian coefficient by $N$ with high probability and differentiating the monomials. All distinct-index terms have expectation under rounding equal to their unrounded values by independence across sites. The full supremum on signs is $O(N)$ with high probability by Gaussian tails. Therefore discarding bad roundings costs $o(NK)$ in the total conditional expected energy, and some admissible rounding has the required average energy up to $o(1)$ per site and leaf. This contradicts (3) exactly as before. For an exponentially summable tail, even on the soft cube its expected supremum divided by $N$ goes to zero with the truncation. Indeed its canonical Gaussian distance is at most $(\sum_{p>M}p^2c_p^2)^{1/2}\|x-y\|_2$ by tensor telescoping, so comparison with a linear Gaussian field gives this assertion for the supremum, and symmetry and the zero value at the origin give it for the absolute supremum. Gaussian concentration controls its fluctuations.

## Related results

[Demin, Zenodo 25771199](https://doi.org/10.5281/zenodo.25771199) treats odd interactions in a broader multispecies setting for prediction, Lipschitz maps, bounded-moment polynomial maps and first-order queries. The small-distance prediction statement there is distinguished from a geometric overlap gap in the paper’s closing discussion. The argument here bounds the constrained energy of a branching tree and treats the overlap-concentrated class directly. The proof uses the Huang–Sellke framework and Panchenko synchronization independently of the prediction estimates.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008030/)

[PC-008030](https://openrsi.foundation/openrsi-physics/commons/p/PC-008030/) · [Huang and Sellke, arXiv:2110.07847, §§2–4 and 6](https://arxiv.org/abs/2110.07847) · [Panchenko, arXiv:1512.04441, Theorems 3–4](https://arxiv.org/abs/1512.04441) · [Chen, Dafnis and Paouris, arXiv:1306.2410](https://arxiv.org/abs/1306.2410) · [Huang and Sellke, spherical result](https://arxiv.org/abs/2303.12172) · [Chen, Huang and Marwaha, 2026](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.APPROX/RANDOM.2026.78) · [Demin, Zenodo 25771199](https://doi.org/10.5281/zenodo.25771199)
