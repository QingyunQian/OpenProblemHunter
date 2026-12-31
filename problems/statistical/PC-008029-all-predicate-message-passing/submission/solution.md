# PC-8029 · All-predicate local message passing and the distinction between two clause couplings

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Optimality of message passing among overlap-concentrated algorithms for every random Max-CSP predicate](https://openrsi.foundation/openrsi-physics/commons/p/PC-008029/)

**Full solution**

For every signed predicate, including those with linear Fourier weight, finite-depth message passing reaches the extended Parisi coefficient without assuming attainment. Uniform overlap concentration under independent clause resampling gives the matching upper bound via the odd-interaction branching estimate. Under exact shared counts, a deterministic unrestricted algorithm for a fixed even XOR predicate instead beats every fixed-depth local message-passing rule at order $1/\sqrt\alpha$. The distinction holds even with uniform concentration in the integer count.

The upper result uses uniform concentration in the Bernoulli retention parameter. The exact-count counterexample also addresses pointwise concentration at every fixed retention probability. It uses exhaustive optimization and does not exhibit a polynomial-time advantage. The local rules have finite radius at each fixed density and accuracy. The construction establishes achievability without a continuum minimizer, extending #16750 and #16984.

## The correlation convention matters

I obtain the following results on the stated model with exactly $m=\lfloor\alpha n\rfloor$ ordered clauses and independent signs.

* Under **uniform concentration for independent clause resampling**, both (i) and (ii) hold for every predicate. For each $t$, independently retain each clause with probability $t$, replacing all other clauses by fresh ones. Uniform means the deviation probability tends to zero uniformly in $t\in[0,1]$ for each fixed accuracy. This is the continuous noise-stability interpretation of the Huang–Sellke hypothesis. The lower bound here needs **no attainment hypothesis**, even for a nonzero linear term.
* If “sharing a fraction $t$” means **exactly** $k=\lfloor tm\rfloor$ common slots, filling the rest independently, the upper claim for this class is false. I give a deterministic algorithm with concentration even uniformly in the integer $k$ and with an advantage of constant order in the coefficient of $1/\sqrt\alpha$ over every fixed-depth local message-passing rule, for a sufficiently high even XOR predicate. It also has concentration under independent resampling at each **fixed** $t$, if uniformity there is dropped. It is an unrestricted algorithm, without a polynomial time guarantee.

These claims distinguish the two possible meanings of the question's shared fraction. High probability for each fixed correlation alone does not justify plugging in a sequence of inverse correlations tending to 1. The distinction arises already for even predicates. The message-passing result itself works with both couplings. Here message passing means the local finite-depth class of the posing paper, with depth allowed to depend on the density and accuracy. Fixed-depth local rules with independent marks at the nodes concentrate uniformly under independent resampling by the two-root argument below.

Write $f_0=\widehat f(\varnothing)$, $\xi(q)=\sum_{S\ne\varnothing}\widehat f(S)^2q^{|S|}$ and $V=\xi'$. Put $R(x,y)=n^{-1}\langle x,y\rangle$. All score comparisons below use the centered energy per site
$$
\frac{1}{n\sqrt\alpha}\sum_{a=1}^m(f_a(x)-f_0),
$$
equal to $\sqrt\alpha$ times the excess fraction up to $o_n(1)$ for fixed $\alpha$.

## 1. Transfer of the odd-interaction obstruction with fixed clause count

Use the [companion Ising branching theorem, §§1–6](https://github.com/QingyunQian/OpenProblemHunter/blob/ff5b4e8ea405e03b0c41d7fe985b5249cc97f3d0/problems/statistical/PC-008030-odd-ising-branching/submission/solution.md). We use its constrained tree bound (3), not an inference of non-Gaussian algorithmic hardness from a Gaussian algorithm. More precisely, given accuracy $\epsilon$, for each increasing mean overlap curve $\chi$ with nonnegative power series coefficients and $\chi(1)=1$, and $m_0\in[-1,1]^n$ with $\|m_0\|^2/n=\chi(0)<1$, there is a finite regular tree with $K\le K_0(\xi,\epsilon)$ leaves and nondecreasing correlations $0=p_0\le\dots\le p_D=1$. For $P_{uv}=p_{u\wedge v}$, indexed by common prefix length, let $\mathcal S$ require leaf overlaps within $\eta$ of $\chi(P_{uv})$ and overlaps with $m_0$ within $\eta$ of $\chi(0)$. For all sufficiently large $n$ and sufficiently small fixed $\eta$, uniformly in those choices, the expected maximum over $\mathcal S$ of the average per-site Gaussian leaf energy is at most $\mathrm{ALG}_\xi+\epsilon$. Gaussian cross covariance is $nP_{uv}\xi(R(x,y))$. The proof there uses a common vector-spin perturbation, positive semidefinite synchronization and the quadratic mesh estimate. It includes $V(0)>0$.

In each slot independently draw a depth $d$ with probabilities $p_d-p_{d-1}$. At each vertex of that depth generate a fresh signed clause for all descendant leaves. Each pair now has exactly the independent resampling coupling with parameter $P_{uv}$. Conditional on all slot depths, clause marks on distinct vertices are independent. By Jensen up the tree the probability all leaves succeed is at least the marginal success probability to the power $K$.

For a prescribed tuple the centered sum across leaves in one slot is a variable $X$ with $|X|\le K$. Across two tuples its covariance is
$$
\sum_{uv}P_{uv}\xi(R(\sigma^u,\tau^v)).
$$
Indeed expectation over literal signs keeps only equal Fourier subsets, and independent sampling of the indices gives each power of the overlap exactly. This also handles repeated variables. Replace the independent slot processes one by one by centered Gaussian processes of that covariance. For any deterministic admissible set $\mathcal S$, the expected maxima of the total processes divided by $nK\sqrt\alpha$ differ by at most
$$
2\log(2)/b+C_{K,b}\alpha^{-1/2},\qquad b>0,\quad\alpha\ge1.
\tag{1}
$$
To see this, smooth the maximum by $(bnK)^{-1}\log\sum_\sigma\exp(b\sum_a X_a(\sigma)/\sqrt\alpha)$. Its approximation error is at most $\log(2)/b$. At a replacement condition on the remaining slots with normalized Gibbs weights $w$. Expand $\log\sum w\exp(sX)$ at 0 to second order, $s=b/\sqrt\alpha$. The first two expected terms agree. The third derivative is a tilted third centered moment bounded by $8\sum w |X|^3e^{sX}\sum w e^{-sX}$ by Jensen, also at intermediate $s$. Its expected value is bounded uniformly by Cauchy–Schwarz and the one-coordinate Gaussian moment bounds with variance at most $K^2$, or by boundedness for a clause. Sum the remainders to get (1). The Gaussian total after scaling has the target covariance times $m/(\alpha n)$, whose effect is $o_n(1)$ by the Gaussian union bound. The same comparison applies to a single unconstrained copy.

For an algorithm take $m_0=\mathbb E A$ and $\chi(t)=\mathbb E R(A(I),A(I_t))$. Orthogonal decomposition on the independent clause coordinates gives $\chi(t)=\sum_{j=0}^m w_j t^j$ with $w_j\ge0$, by grouping squared norms by support size. A constant output cannot achieve positive excess with nonvanishing probability. Otherwise choose the tree above. Uniform concentration and conditional Jensen at zero give membership in $\mathcal S$ with high probability. With common random coins average the curve over the seed, then select a seed with nonvanishing conditional success and small conditional deviations at the boundedly many chosen correlations, as in §6 of the companion theorem. For this averaged convention choose the initial grid from the averaged zero-correlation overlap, before conditioning. The resulting conditional mean has squared norm per spin within $o(1)$ of $\chi(0)$ and can be used in the same tree estimate with this vanishing error. The argument also covers the convention of uniform overlap concentration for typical fixed seeds.

First choose the Gaussian tree accuracy below one quarter of the requested margin, then $b$ large in (1) and then $\alpha$ large uniformly for $K\le K_0$. The constrained sparse maximum concentrates by bounded differences over the $m$ independent slots, each of effect at most $1/(n\sqrt\alpha)$. Positive marginal success along a subsequence would give positive probability of exceeding the bound simultaneously on the entire tree. This proves (i) under the stated uniform continuous convention.

## 2. A discrete dual with an initial random field

For the lower bound I build on [the finite-grid method for even predicates, #16750](https://github.com/nikkilkuang/physics-commons-solutions/blob/a671f534ca0d67414e15298fe604c72fa2dcd310/PC-8028/solution/solution.md) and the two-phase idea in [the linear-weight solution under attainment, #16984](https://github.com/nikkilkuang/physics-commons-solutions/blob/da21813542c7d90ff19f04bbc99d081113a97cf3/PC-8031/solution/solution.md). A new issue is that the first field has macroscopic variance and the inactive grid constraints before the first active multiplier need not be equalities. We reach the first active time to grid accuracy by conditional projections, supply the missing variance locally and then use delayed increments. This avoids a continuum optimizer.

If $V$ is constant, optimize the sum of linear coefficients at each vertex. Its centered per-site score tends at large density to $\mathbb E|\mathcal N(0,V(0))|$ by the centered signed Poisson limit and uniform second moments. This equals the functional since $\xi''=0$. This includes constant predicates. Otherwise $V$ is strictly increasing and convex on $[0,1]$.

Let $B_v$ be standard Brownian motion, $t_j=j/L$, $j=1,\ldots,L$. Write $S=B_{V(1)}$ and $\mathcal H_j=\sigma(B_{V(t_i)}:1\le i\le j)$. Consider
$$
D(\lambda)=\sup_{|Y|\le1}
\left[\mathbb E[YS]+\tfrac12\sum_{j=1}^{L-1}\lambda_j
(\|\mathbb E[Y\mid\mathcal H_j]\|_2^2-t_j)\right],\qquad\lambda_j\ge0,
\tag{2}
$$
with terminal $Y$ measurable at $\mathcal H_L$. Then $D(\lambda)\ge\mathrm{ALG}_\xi$. Here are details to track the initial field. Each squared conditional mean can be replaced by the supremum of $\mathbb E[2u_jY-u_j^2]$ over bounded adapted actions in $[-1,1]$. Maximizing over $Y$ gives the absolute value of $S+\sum\lambda_j u_j$. Thus the value before subtracting the deterministic penalty is the backward recursion from $U_L=|\cdot|$,
$$
U_j(x)=\max_{|u|\le1}
\big\{\mathbb E U_{j+1}(x+\lambda_j u+\sqrt{V(t_{j+1})-V(t_j)}Z)-\lambda_j u^2/2\big\}
$$
averaged at $B_{V(t_1)}$, where $Z$ is standard Gaussian. The same value results if the Brownian past at each observation is available because future increments are independent.

To compare to the Parisi functional take step profiles supported on $[t_j-\eta,t_j)$ of respective masses $\lambda_j$ against $dV$, $\eta<1/L$. In the scalar log-moment recursion, a pulse of variance $v$ and mass $\lambda>0$ acts by
$$
\frac v\lambda\log\mathbb E\exp[(\lambda/v)h(x+\sqrt v Z)].
$$
As $v\to0$ this converges uniformly for 1-Lipschitz $h$ to $\max_u[h(x+\lambda u)-\lambda u^2/2]$ with $|u|\le1$. Indeed completing the square outside $|u|\le 1$ shows the loss there is at least $\lambda(|u|-1)^2/2$ relative to the best value. Inside, integrate over an interval of length $v$ at a maximizer for the lower bound, using the uniform Lipschitz bound there. The resulting log correction is $O_\lambda(v|\log v|)$. The other heat steps converge by Lipschitz continuity and every recursion contracts the uniform distance. The initial field has variance $V(0)$ and the heat step up to $t_1$ adds $V(t_1)-V(0)$. Thus these functionals converge to (2), proving the comparison.

A finite minimizer exists by continuity and $D\ge\tfrac12\sum_j\lambda_j(1-t_j)$ using $Y=1$. At a minimizer the optimal terminal sign $Y$ can be chosen odd and
$$
q_j=\mathbb E(\mathbb E[Y\mid\mathcal H_j])^2\ge t_j,\qquad
\lambda_j(q_j-t_j)=0,\qquad
\mathbb E[YS]=D(\lambda).
\tag{3}
$$
For completeness, the backward functions are even, convex and 1-Lipschitz. At a differentiability point of $U_j$ with $\lambda_j>0$ any maximizing $u$ is the derivative of the smoothed continuation at the shifted state by first-order optimality, including one-sided optimality at the endpoints. This derivative also equals $U_j'(x)$ by touching, hence the maximizing shift is unique. Each forward state before the next action has a density from its fresh Gaussian, so uniqueness holds almost surely, and shifts are odd. At zero mass use zero shift. The terminal state has no tie. Under changes of multipliers the value functions converge uniformly by the Lipschitz bound. Coupling the forward recursions, compactness and uniqueness imply almost sure convergence of the shifts and terminal sign, including at a disappearing mass. Thus the conditional square norms converge. Comparing the two optimizers in (2) yields derivative $(q_j-t_j)/2$, a right derivative at 0, proving (3).

Let $r=t_a$ be the first strictly positive multiplier time, or 1 if none exists. At all grid points from $r$ onwards $q_j=t_j$. To verify this between two marked points $t_i<t_j$ (positive multipliers and 1), condition just after the action at $i$. Up to $j$ the state only adds Gaussian increments. The conditional terminal mean at $j$ is a function of that state. For $i<l<j$ use two copies of its noise with correlation $\rho=(V(t_l)-V(t_i))/(V(t_j)-V(t_i))$. Expanding the function in Hermite polynomials, its cross moment is bounded by the squared mean plus $\rho$ times the variance, since $\rho^k\le\rho$ for $k\ge1$. This gives $q_l\le t_i+\rho(t_j-t_i)\le t_l$ by convexity of $V$. Apply (3). If $V(0)=0$ this also works from the marked time 0 using oddness.

## 3. Reaching the first active point

Assume first $V(0)>0$. Up to $r$ the optimal sign depends on the observed history only through $B_{V(r)}$ and later innovations. Put
$$
\psi(x)=\left\|\mathbb E[Y\mid B_{V(x)}]\right\|_2^2,\qquad 0\le x\le r.
$$
The Hermite expansion of $h(B_{V(r)})=\mathbb E[Y\mid B_{V(r)}]$ gives $\psi(x)=\sum_{j\ge1}a_j^2(V(x)/V(r))^j$. It is strictly increasing and strictly convex since $h$ is odd, bounded, has squared norm $r>0$, and cannot be linear. Also $\psi(r)=r$ and $\psi(t_i)=q_i\ge t_i$ for $t_i<r$. In particular $\psi(x)>x$ when $x<r-1/L$. Otherwise strict convexity with the point $r$ contradicts the preceding grid inequality.

Start at $x_0=0$ and iterate $x_{i+1}=\psi(x_i)$ until $x_k\ge r-2/L$. This takes finitely many steps by continuity and the preceding strict inequality, and $x_k<r$. Use messages that are successive conditional means of $Y$. Message 0 is zero. A message of second moment $x_i$ produces a cumulative field $H_i$ of variance $V(x_i)$, with the law of $B_{V(x_i)}$ jointly up to this point, as verified below. Thus for $i<k$ the next message is the conditional mean given $H_i$. At $k$ add a fresh independent seed of variance $u=V(r)-V(x_k)$ to $H_k$ and use the sum as the simulated $B_{V(r)}$. The next message is $h$ of this sum. This exact restart costs only $u\le2\|\xi''\|_\infty/L$ in missing variance. All previous conditional means remain correct by independent increments.

Now each message at $t_j$, $a\le j<L$, generates the next cumulative field of variance $V(t_j)$, with independent increment from the preceding field. Use that increment standardized and rescaled to variance $v_{j+1}=V(t_{j+1})-V(t_j)$ as the simulated innovation into time $t_{j+1}$. Its actual variance is $u$ for $j=a$ and $v_j$ thereafter. The next message is the conditional mean at that grid time. At 1 use the terminal sign as the readout, generating no further field. If $a=L$ read out immediately after the restart.

The resulting simulated endpoint $S$ differs from the last cumulative field $H_{\rm last}$ in squared $L^2$ by at most
$$
u+(\sqrt{v_{a+1}}-\sqrt u)^2+
\sum_{j=a+1}^{L-1}(\sqrt{v_{j+1}}-\sqrt{v_j})^2
\ \le\ 6\|\xi''\|_\infty/L,
\tag{4}
$$
omitting the second and third terms if $a=L$. This follows from independence, monotonicity of $v_j$ and $(\sqrt s-\sqrt t)^2\le |s-t|$. When $V(0)=0$ use a seed of variance $V(t_1)$ for the first observation and then the same delayed updates. The moments equal $t_j$ throughout, so the same estimate follows with first variance $V(t_1)$ and successive differences starting at $j=1$.

By construction each message $M_i$ is the conditional expectation of the terminal $Y$ given the simulated observations so far, including the seed once used. Ignoring the seed before its first use is part of the schedule. In particular $\mathbb E[M_i M_j]=\mathbb E M_i^2$ for $i\le j$, and $\mathbb E[M_iY]=\mathbb E M_i^2$.

## 4. Sparse implementation and the score

For a finite sequence of bounded message functions $M_j$ of a vertex seed and the preceding fields, use directed fields
$$
H_{v\to a,j}=\alpha^{-1/2}\sum_{b\ni v,\ b\ne a}
\partial_v f_b((M_{w\to b,j})_{w\in b}).
$$
Here $f_b$ is the signed multilinear extension, and the derivative omits the recipient variable. Omit repeated-variable clauses in the updates. Evaluate the terminal function $F$ on fields including all clauses and round independently to signs with these means. Seeds are independent at different vertices. First use smooth functions in $[-1,1]$ with bounded first and second derivatives.

At fixed $\alpha$, the directed local limit at a vertex has independent Poisson counts of mean $\alpha$ for each of the clause positions, with fresh descendants. Indeed for a bounded exploration each position hit has probability $1/n+O(n^{-2})$ and a multiple hit costs $O(n^{-2})$ per clause. The multinomial rare counts have the specified limit. Stop the fixed-radius exploration after a large finite number of discoveries, then let this bound grow using almost sure finiteness on the limiting tree. Two uniform roots have disjoint independent limiting neighborhoods. Consequently the fraction concentrates around its limiting one-clause expectation $p_\alpha$. For two coupled instances the analogous union exploration uses common and private counts of densities $t\alpha,(1-t)\alpha,(1-t)\alpha$. This gives concentration of overlap by the two-vertex second moment, uniformly since any sequence of parameters has a convergent subsequence. It works for exact counts as well, and with common or independent i.i.d. vertex marks.

As $\alpha\to\infty$ the field vector on the limiting tree is asymptotically centered Gaussian, independent of the vertex seed, with deterministic covariance recursion
$$
\mathbb E H_i H_j=V(\mathbb E M_i M_j).
\tag{5}
$$
Induct on the last field, using the directed histories in independent child branches. The vector of branch contributions is bounded and centered by the recipient sign. Its summed second moment across all recipient positions is $\sum_{S\ne\varnothing}|S|\widehat f(S)^2(\mathbb E M_i M_j)^{|S|-1}$ by orthogonality of the signs on the entire clause. The constant term in this sum for $|S|=1$ supplies the initial random field. Expansion of the Poisson characteristic exponent has third-order remainder $O(\alpha^{-1/2})$ at each fixed frequency, proving the joint limit by induction.

The same calculation with a terminal readout in place of the first message gives
$$
\lim_{\alpha\to\infty}\sqrt\alpha(p_\alpha-f_0)=
\sum_j V(\mathbb E F M_j)\,\mathbb E[\partial_j F].
\tag{6}
$$
Indeed remove the root clause on the tree. At endpoint $i$ it changes the full field $j$ from the removed value by exactly $\alpha^{-1/2}\partial_i f_a(\mathbf M_j)$. Taylor expand the expected rounded score $f_a(\mathbf F)$ in these shifts, with uniformly $O(1/\alpha)$ remainder. The constant term averages to $f_0$. In the linear term $\partial_j F$ depends only on the omitted endpoint history, independent of the other endpoints and root signs. The product of the two clause derivatives at $\mathbf F,\mathbf M_j$ gives the same Fourier sum as (5) after sign averaging. This proves (6) and specifies the field derivatives as derivatives in cumulative coordinates.

For the ideal conditional-mean schedule in §3, (5) is exactly the Brownian covariance stated there. To justify smoothing without assuming differentiability of an optimizer, approximate each ideal message and the readout by bounded smooth functions of the same observed variables. Every ideal function is almost everywhere continuous under its ideal inputs, up to choosing versions. The action shifts in the scalar recursion are nondecreasing functions of the state by the derivative characterization of the convex value functions. They have at most countably many discontinuities and all pre-action states have densities. In the terminal sign there is also a fresh continuous observation. Integrating over later independent noises then gives the same almost-everywhere continuity for conditional means by dominated convergence. All field increments actually used have positive variance. One may mollify with shrinking compact kernels on the observed coordinates. The resulting functions converge at every continuity point even under perturbations of the argument tending to zero. By induction in (5), coupling finite Gaussian vectors by continuous covariance square roots, the message laws and moments converge to the ideal ones. The ideal field covariance matrix $\Sigma$ is nonsingular by positive increment variances (the zero field for $V(0)=0$ is omitted). Thus for fine approximations their matrices $\Sigma'$ are invertible. By Gaussian integration by parts the right side of (6) equals
$$
\mathbb E\left[F\, c^\top(\Sigma')^{-1} H\right],\qquad c_j=V(\mathbb E F M_j).
$$
In the limit $c$ is exactly the last column of $\Sigma$, because of the conditional-mean identities. This expression tends to $\mathbb E[Y H_{\rm last}]$ by the moment convergence and Gaussian uniform integrability. In particular no derivative bounds uniform in smoothing are required.

Together (2)–(4) give a limiting coefficient at least $\mathrm{ALG}_\xi-\sqrt{6\|\xi''\|_\infty/L}$. Choose $L$ first, then finite smoothing, then sufficiently large density to leave strict slack below the requested error. The fixed-density concentration completes (ii). No continuum optimizer is used. If a finite representation is desired, the finitely many bounded smooth readouts can be approximated on compact boxes by smooth partitions of unity with rational data, retaining the range, with arbitrarily small effect by the same covariance argument.

## 5. A distinction for exact shared counts

Here is the promised counterexample for exact shared counts. It also explains the role of uniformity in the continuous version.

### A gap for a fixed even parity predicate

Take $f=(1+\prod_{i=1}^p x_i)/2$ with $p$ a sufficiently large **fixed** even integer, so $\xi(q)=q^p/4$. The Gaussian optimum per spin stays bounded below by a positive constant as $p$ increases. Indeed greedily choose signs with all pairwise Hamming distances between $n/4$ and $3n/4$. Each choice removes at most $2\exp(n h(1/4)+o(n))$ words, where $h$ is binary entropy in nats. Gaussian comparison with independent normals of variance $n(1-2^{-p})/4$ using the pairwise distance inequality gives a lower bound
$$
\tfrac12\sqrt{2(1-2^{-p})(\log 2-h(1/4))}-o_n(1).
$$
By (1) with one leaf this transfers with arbitrarily small loss to the sparse optimum for large fixed density, also with high probability by bounded differences.

In contrast, $\mathrm{ALG}_\xi\to0$. In (2) use just one observation at $t=1-3\log(p)/p$ (the pulse proof works for any grid). Write $A=\sqrt{V(1)-V(t)}$, $S=B_{V(t)}+AZ$ and $M=\mathbb E[Y\mid B_{V(t)}]$. For $b=\sqrt{6\log p}$,
$$
\mathbb E[YZ]\le b(1-\mathbb EM^2)+2\mathbb E[|Z|1_{|Z|>b}].
$$
Subtract $\operatorname{sgn}(M)$ inside the expectation and use the conditional absolute difference $1-|M|$. Taking multiplier $2Ab$ gives the upper bound $\sqrt{V(t)}+Ab(1-t)+2A\mathbb E[|Z|1_{|Z|>b}]$, which goes to zero. Fix $p$ for which the two bounds have strict separation. By §1 any local message-passing algorithm as specified has at most the smaller coefficient up to arbitrarily small slack.

### An optimizer with a discontinuous overlap curve

For fixed large $\alpha$ use a small positive deletion probability $\delta$ with $2\delta\sqrt\alpha$ less than a quarter of that separation. Prepare $n$ independent random tables. Each table stores an independent Bernoulli deletion decision for each slot and a uniform vector of vertex signs. Define the table index to be the sum of the **first variable indices** of all clauses modulo $n$. Use the selected table to delete slots and gauge the remaining problem by its vertex signs (multiply each literal sign by its variable's gauge). Find the lexicographically first maximizing assignment by exhaustive search, then undo the gauge. On the original instance this loses at most the deleted fraction from the optimum. The deletion fraction is at most $2\delta$ with high probability, simultaneously for all tables by a union bound. Nothing in the overlap-concentration definition bounds computation time.

For exact $k<m$ common slots the table indices agree with probability $1/n$, since at least one independent uniform index remains in each instance. On distinct indices the tables are independent, conditional on the complete inputs. Therefore for the expected squared overlap one may use independent tables in the two runs, paying at most $1/n$. At $k=m$ the original algorithm with a common table collection gives overlap one identically.

Consider independent tables, condition on the two index hypergraphs and temporarily fix deletion masks. For distinct vertices $i,j$ let $g_{ij}$ be the conditional mean over the gauge of the product of their output signs, as a function of retained clause parities. The signs of parity clauses are independent uniform bits. Under a vertex sign change $s$, $g_{ij}$ transforms by $s_i s_j$, by change of variables in the uniform gauge. Consequently its Fourier support consists only of sets of retained clauses whose odd-incidence boundary is precisely $\{i,j\}$, counting all occurrences. In an even-uniform hypergraph such a set must connect $i$ to $j$, by parity within each connected component. This includes repeated variables. Thus on a graph where $i,j$ are separated by at least $l$ clauses every Fourier support has size at least $l$.

Averaging the product of the two $g_{ij}$ over literal signs retains only equal supports inside the shared slots. By Cauchy–Schwarz its absolute value is bounded by the geometric mean of the two squared Fourier masses on supports surviving the opposite mask within the shared slots. For the first mass, condition on its own mask. Each support survives the opposite independent deletions with probability at most $(1-\delta)^l$ if the first graph distance is at least $l$. Its entire squared Fourier mass is at most one by Parseval. The same holds on the other side. Another Cauchy–Schwarz after averaging masks gives bound $(1-\delta)^l$ when both distances are at least $l$.

At fixed $\alpha,p,l$ a uniform distinct pair has distance less than $l$ with probability $O_{\alpha,p,l}(1/n)$ in either graph by counting paths, uniformly in $k$. Expanding the squared overlap in pairs, including the diagonal $1/n$, now bounds its expectation by $(1-\delta)^l+o_n(1)$ uniformly for $k<m$. Let $l$ grow after $n$. The overlap tends to zero in $L^2$ uniformly there.

One can fix the tables deterministically. For each $k<m$ the expected squared overlap over inputs is a function of the $n$ independent tables with bounded differences $2/n$ since either marginal index is uniform. Concentration and a union bound over $m$ choices give a single sequence of collections with vanishing maximum and the stated bound on deletion fractions. These finite tables can even be chosen by exhaustive finite search minimizing the maximum squared-overlap expectation under the deletion caps, since exact input distributions are finite.

Thus the rule is overlap-concentrated for every exact shared count, and for every fixed independent retention probability $t<1$ by conditioning on the count. For $t=1$ it gives the same assignment twice. For independent retention with $t=1-1/m$, however, the probability of all slots shared tends to $e^{-1}$, so the overlap fails to concentrate. This proves why the positive result for the uniform independent-resampling convention and the counterexample for the literal count convention are compatible.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008029/)

[PC-008029](https://openrsi.foundation/openrsi-physics/commons/p/PC-008029/) · [Chen, Huang and Marwaha, Definition 1.4](https://arxiv.org/abs/2310.01563) · [Jones, Marwaha, Sandhu and Shi, §6](https://chrisjones.space/assets/papers/random-max-csps-inherit.pdf) · [Huang and Sellke](https://arxiv.org/abs/2110.07847) · [PC-8030 companion theorem](https://github.com/QingyunQian/OpenProblemHunter/blob/ff5b4e8ea405e03b0c41d7fe985b5249cc97f3d0/problems/statistical/PC-008030-odd-ising-branching/submission/solution.md) · [Even-predicate finite grid, #16750](https://github.com/OpenRSI-Foundation/physics-commons/issues/16750) · [Linear-weight two phases, #16984](https://github.com/OpenRSI-Foundation/physics-commons/issues/16984) · [Earlier XOR response method, #319](https://github.com/OpenRSI-Foundation/physics-commons/issues/319) · [Whole-clause comparison, #6648](https://github.com/OpenRSI-Foundation/physics-commons/issues/6648)

## Prior work on this problem

There was no earlier submission found for this exact card. The finite-grid proof [#16750](https://github.com/OpenRSI-Foundation/physics-commons/issues/16750) treats even predicates and [#16984](https://github.com/OpenRSI-Foundation/physics-commons/issues/16984) treats linear weight under attainment. I combine an unconditional all-predicate lower bound with a transfer of the constrained branching theorem [#17042](https://github.com/OpenRSI-Foundation/physics-commons/issues/17042) and give a separate counterexample for exact shared counts.
