# A clock-independent test of Randium aging

**Answer.** A common equilibrium curve in an additive material time fails, even if the clock rate may depend on the whole preparation history. This implies failure for an instantaneous rate determined by just one structural parameter. I give two obstructions, one for a fixed random table and one that persists at infinite size. An equilibrium-reference test at finite time shows the size and sign of the effect. The result concerns an exact description across waiting times and jump sizes. It permits good approximate collapse in a particular window.

## Model and null hypothesis

I use the $`N=M=L^2`$ version of [Randium](https://arxiv.org/pdf/2511.02991), $`L\ge5`$, on the periodic square lattice, with a different particle label at every site. Independent standard Gaussian entries are attached to unordered pairs of labels. Energy $`E`$ is their sum on the $`2N`$ occupied bonds. Write $`x`$ for initial inverse temperature and $`b>0`$ for final inverse temperature. Start with the Gibbs law at $`x`$ for the **fixed** table and jump to $`b`$ at time zero. Use random sequential attempts, Poissonized with rate $`1/2`$ per undirected bond, or one attempt per particle per unit time. If $`y=\sigma^e`$ swaps the two sites of bond $`e`$, the transition rate is


```math
r_e(\sigma)=\tfrac12 a(E(y)-E(\sigma)),\qquad
a(u)=e^{-b\max(u,0)}.
```


This fixes the time convention. The infinite-volume fixed-time result also applies to uniform sequential attempts at deterministic attempt count $`\lfloor Nt\rfloor`$. Each extra attempt changes an overlap by at most $`2/N`$. Coupling the attempt lists and using the mean absolute Poisson count error gives a vanishing error at either endpoint.

Write $`F(\sigma)`$ for the site-by-label indicator array divided by $`\sqrt N`$. Its scalar product is the requested structural overlap. Let $`Q(s,t)=\mathbb E[F(X_s)\cdot F(X_t)]`$, $`s\le t`$, and let $`R(h)`$ be its stationary value at lag $`h`$ in the final bath. By reversibility $`R`$ is a positive sum of decaying exponentials plus a constant, strictly decreasing at finite lags (the chain connects all permutations). A common master curve with equilibrium rate normalized to one requires


```math
d(s,t)=R^{-1}(Q(s,t))=\xi(t)-\xi(s).
```


In particular $`d_{02}=d_{01}+d_{12}`$ on every ordered triple. This is also sufficient for a nondecreasing clock if the inverse is defined with nonnegative values, by setting $`\xi(t)=d(0,t)`$. A value outside the reference range already rules out the hypothesis.

## A local invariant of this test

Put $`q(s,h)=Q(s,s+h)`$, $`A(s)=-q_h(s,0)`$, $`B(s)=q_{hh}(s,0)`$ and $`H(s)=B(s)+A'(s)`$. Subscript $`*`$ denotes final equilibrium. Taylor expansion of the inverse about $`R(0)=1`$ gives


```math
d(s,s+2h)-d(s,s+h)-d(s+h,s+2h)
=\frac{H_*[A(s)/A_*]^2-H(s)}{A_*}\,h^2+O(h^3).
\tag{1}
```


Thus $`H/A^2`$ must be the same at every waiting time and for every jump. This argument requires no differentiability postulate on a fitted clock. The inverse supplies the derivatives.

Let $`\mathcal L`$ be the jump generator and $`Y=X_s`$. We have


```math
A=\frac2N\mathbb E\sum_e r_e(Y),\qquad
H=\frac1N\mathbb E\sum_e r_e(Y)
\left[4r_e(Y^e)+\sum_{f\sim e} r_f(Y^e)\right].
\tag{2}
```


Here $`f\sim e`$ denotes the six distinct other bonds sharing one site with $`e`$. Indeed $`A=-\mathbb E[F\cdot\mathcal LF]`$, $`B=\mathbb E[F\cdot\mathcal L^2F]`$. Subtracting $`\mathbb E\mathcal L(F\cdot\mathcal LF)`$ from the latter leaves the sum of $`r_e(Y)(F(Y)-F(Y^e))\cdot\mathcal LF(Y^e)`$. The scalar product of the reverse swap increment with a second increment out of $`Y^e`$ is $`4/N`$ for reversal, $`1/N`$ for an incident bond and zero otherwise. Therefore the instantaneous rate measures one acceptance, while the curvature also resolves the second move after the local environment has changed.

## Fixed-table theorem

For almost every table, at any fixed $`b>0`$, already $`s=0`$ violates (1)'s necessary equality except at finitely many initial inverse temperatures. In particular both small heating and small cooling jumps fail sufficiently close to equilibrium. Here and below a zero jump is excluded from that statement.

Label the different occupied bond sets by $`i`$. Their energies $`E_i`$ are almost surely distinct since they are different zero-one linear forms of the table. Moreover $`2E_i=E_j+E_k`$ requires $`j=k=i`$ almost surely, by the same zero-one property and finiteness. Let $`w_i`$ be the positive multiplicity and $`a_i,h_i`$ the conditional values of the two functions in (2) on level $`i`$, under the uniform law there. If equality held throughout an interval of $`x`$, then with $`c=H_*/A_*^2>0`$,


```math
\left(\sum w_i h_i e^{-x E_i}\right)\left(\sum w_i e^{-x E_i}\right)
=c\left(\sum w_i a_i e^{-x E_i}\right)^2
```


would be an identity. Equating the isolated coefficients of $`e^{-2xE_i}`$ gives $`h_i=c a_i^2`$. The identity now forces the Gibbs variance of $`a_i`$ to vanish. Yet every swap out of the highest level is downhill and every swap out of the lowest is uphill. A single adjacent transposition changes the occupied bond set on this lattice. Thus the activities differ. A nonzero finite sum of exponentials with distinct real exponents has only finitely many real zeros, by factoring off the smallest exponent and inducting with Rolle's theorem. At a nonexceptional $`x`$ the defect also persists for a positive interval of waiting times by continuity.

## Why the violation can survive the size limit

First take $`N\to\infty`$ at fixed $`x,b`$ and fixed observation times. I give the local Gibbs argument because directly generating a strongly equilibrated finite random table would otherwise be a source of bias.

Normalize the partition function $`Z`$ by the number of permutations. Then $`\mathbb E Z=e^{Nx^2}`$, and $`\mathbb E Z^2/(\mathbb E Z)^2=\mathbb E_\pi\exp(x^2 J)`$ with $`J`$ the number of common edges of the square torus and a uniform relabeling. This ratio is $`\exp(o(N))`$. Indeed for fixed $`0<\epsilon<1`$, $`J\ge\epsilon N`$ would give a matching of at least $`k=\lfloor\epsilon N/8\rfloor`$ common edges by greedy selection (a chosen edge excludes at most seven). For each of at most $`2^{2N}`$ candidate matchings, expose the random images of its endpoints pair by pair. At each step the conditional chance of adjacency is at most $`4/(N-2k)`$, so the upper tail is $`\exp(-\Omega_\epsilon(N\log N))`$. Split the exponential moment at $`\epsilon N`$ and let $`\epsilon`$ decrease.

Consequently Paley–Zygmund gives $`\mathbb P(Z\ge \mathbb E Z/2)\ge e^{-o(N)}`$. The Gaussian Lipschitz constant of $`\log Z`$ is at most $`|x|\sqrt{2N}`$ by taking a Gibbs average of bond indicators. Gaussian concentration together with Jensen's upper bound implies $`\mathbb E\log Z=\log\mathbb E Z-o(N)`$ and almost surely $`\log Z=\log\mathbb E Z+o(N)`$ (trivial at $`x=0`$).

Consider a bounded local statistic averaged over sites, expressed in terms of the initial pair energies in a fixed neighborhood, with the labels named by their initial positions. Under the joint weight $`e^{-x E}/\mathbb E Z`$ relative to disorder times uniform configuration, the initial occupied pairs are independent $`\mathcal N(-x,1)`$ and all other pairs are independent $`\mathcal N(0,1)`$. The spatial statistic concentrates at its tilted mean with tail $`e^{-cN}`$ for each fixed positive tolerance. This follows by coloring the translates into finitely many disjoint-neighborhood classes and applying bounded-variable concentration to each. Equivalently one can use bounded differences on the $`O(N)`$ local pair variables. The expectation over disorder of the **unnormalized** bad-set weight divided by $`\mathbb E Z`$ has this same bound. Markov's inequality and summability show it is eventually at most $`e^{-cN/2}`$ for almost every table sequence. Dividing by $`Z/\mathbb E Z`$ proves the quenched local claim.

This suffices for (2) and for overlaps at fixed finite times. To see the latter, use independent local proposal clocks and accept/reject uniforms. Tracing a site's label history backwards, each event can require the previous labels of the two sites and their neighbors. A dependency reaching distance $`R_0`$ by time $`T`$ needs a sequence of at least $`R_0/2-O(1)`$ locally linked proposals in time order. Its probability is bounded by a tail of $`\sum_k(cT)^k/k!`$ by bounded branching and the Poisson factorial moments. Hence conditional expected overlap can be approximated uniformly by a bounded local function. The same reasoning applies for a fixed finite list of endpoints. Taylor remainders near zero are uniform as well. Applying the generator up to three times to a single label indicator, or to an indicator of agreement with a pinned label, uses only bounded rates and a bounded enlarged neighborhood. For mixed derivatives one can keep a copy of the initial label and use the generator on the two copies for the common part of their evolution. Equivalently expand $`q(s,h)`$ first in $`h`$ and then its local coefficients in $`s`$. The inverse at zero is regular since $`A_*>0`$.

**The local calculation.** For a proposed exchange, six initial bonds are lost and six fresh ones added. Its energy increment $`U`$ is $`\mathcal N(6x,12)`$. For a second exchange touching the first, let $`V`$ be the second increment, and $`j`$ the number of original occupied bonds absent after both swaps. The joint law has

```math
\mathbb E V=(j-6)x,\quad \operatorname{Var}V=12,\quad
\operatorname{Cov}(U,V)=j-12.
```

This follows from the mean $`jx`$ and variance $`2j`$ of $`U+V`$. Reversal gives $`j=0`$, $`V=-U`$. For the other six second bonds, the three sites are cyclically permuted. Of the two internal bonds one is lost. Of eight external bonds all are lost for a straight triple, and one is retained for a bend because the endpoints share another neighbor. Thus there are two cases with $`j=9`$ and four with $`j=8`$. Write $`P=\mathbb E a(U)`$ and $`J_j=\mathbb E[a(U)a(V)]`$. Equation (2) reduces to


```math
A=2P,\qquad H=2J_0+J_9+2J_8.
\tag{3}
```


These are explicit Gaussian integrals. As a function of $`x`$ each is real analytic, by translation of the Gaussian density (for $`J_0`$, use only $`U`$). At fixed $`b>0`$ and large $`x`$, $`P\sim e^{-6bx+6b^2}`$ by completing the square. The negative tail is Gaussian in $`x`$, so $`J_0\sim P`$ as well. Thus $`H/A^2\ge J_0/(2P^2)\to\infty`$. It cannot equal its equilibrium value except on a discrete set of initial temperatures. This proves a thermodynamic obstruction without any finite-size extrapolation of the simulation. It also identifies a reason for it. The activity becomes small after a very cold preparation, but an accepted uphill swap almost guarantees acceptance of its direct reverse if proposed next.

## Numerical tests

At $`b=.75`$ the following values of (3) use one-dimensional Gaussian quadrature conditional on the first cost. For a normal cost with mean $`\mu`$ and standard deviation $`\sigma`$ the acceptance average is

```math
\Phi(-\mu/\sigma)+e^{-b\mu+b^2\sigma^2/2}\Phi(\mu/\sigma-b\sigma).
```


|initial $`x`$|$`A`$|$`H`$|$`H/A^2`$|
|---:|---:|---:|---:|
|.35|.82499|1.02637|1.50801|
|.65|.48130|.57263|2.47197|
|.75|.38786|.45450|3.02122|
|.85|.30689|.35437|3.76265|
|1.15|.13637|.15156|8.14998|

For a separate finite-lag check, I used the tilted initialization above on $`12^2`$ and $`24^2`$ tori, drawing a fresh table in each of 600 independent trajectories per size and temperature. The table remains fixed during each trajectory. At $`x=b`$ this gives the equilibrium **limiting local** reference, with possible finite-torus bias. No claim of an exact finite-size quenched sampler is needed. I sampled the reference at intervals of $`1/16`$ up to time 32, made the sample means nonincreasing by a running minimum, and used linear interpolation for the inverse. With endpoints $`s,s+h,s+2h`$, measure


```math
D=(d_{02}-d_{01}-d_{12})/(d_{01}+d_{12}).
```


The table gives $`D`$ for $`h=2`$. Parentheses are bootstrap standard errors in the final digits from 500 resamples of whole trajectories including the shared equilibrium set.

|$`x`$|$`L=12,s=0`$|$`L=24,s=0`$|$`L=24,s=1`$|$`L=24,s=4`$|
|---:|---:|---:|---:|---:|
|.35|.133(15)|.163(8)|.135(8)|.087(7)|
|.65|.031(14)|.060(7)|.043(7)|.030(7)|
|.85|−.053(11)|−.053(6)|−.047(6)|−.039(6)|
|1.15|−.209(9)|−.209(5)|−.196(5)|−.163(5)|

For instance at $`L=24,x=1.15,s=0,h=2`$ the three raw mean overlaps are .83725, .80236, .75050. The joint interval has less inferred material duration than the sum of its parts. At $`x=.35`$ the discrepancy goes the other way. Across both sizes and all nine combinations of $`s=0,1,4`$ and $`h=.5,2,6`$, doubling the inverse grid spacing changes $`D`$ by less than .005. This sensitivity test is not an error bound. The standard errors measure simulation noise only. Results at smaller jumps are closer to an approximate clock, with discrepancies still visible during structural relaxation.

[The generator](randium.cpp) stores the raw counts in [C12.txt](C12.txt) and [C24.txt](C24.txt). For the reference, counts are in time order. For each jump they are ordered by waiting time, then half-interval, then the pairs 01, 12, 02. [The analysis](check.py) also checks the local geometry and equilibrium activity. [Full results](output.txt) and [reproduction commands](log.md) are provided. The triangular test follows the material-time question studied for [other liquids](https://arxiv.org/abs/2601.17996). The microscopic obstruction and the tilted initialization here use the specific disorder and exchange structure of Randium.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
