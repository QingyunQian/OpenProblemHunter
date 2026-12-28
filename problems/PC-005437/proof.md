# Free-energy conditioning cancels the high-sector common covariance at the odd-p saddle

Restrict to odd p throughout. For even p, flipping either replica preserves the Gibbs law and any |Q| window but negates Q. Thus the within-window mean is exactly zero sample by sample and the signed-overlap disorder term vanishes. The odd-p low-sector collision formula cannot be applied to signed antipodal pairs.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10576#issuecomment-8124478055) suggested the breakpoint correction and pointed to [Subag and Zeitouni](https://arxiv.org/abs/1509.03098) for extremal critical values.

The important distinction is between a **block pattern** and a **conditional draw**. Conditioning the two replicas on being in the same state at fixed disorder makes the state weights proportional to their squares. Two such draws need not visit different states. I derive the resulting dictionary at Gaussian 1RSB saddle order and test it in finite spheres. The continuation is a replica prediction, not a rigorous theorem about convergence of Gibbs measures.

## The sampling convention

Write $J$ for the disorder, $w_i$ for its Gibbs state weights and $S=\sum_i w_i^2$. Draw a pair of equilibrium replicas at fixed $J$, retaining only high (same state) or low (different state) overlap. For the low sector use unordered labels. The conditional label weights are
$$
p_i^+=w_i^2/S,\qquad p_{ij}^-=2w_iw_j/(1-S),\quad i<j.
$$
Assume the sector masses are nonzero. If $X=Q_{12}$, $L$ is this label and $u_L=\mathbb E[X\mid J,L]$, the desired three variances times $N$ are
$$
T=N\mathbb E\operatorname{Var}(X\mid J,L),\quad
A=N\mathbb E\operatorname{Var}(u_L\mid J),\quad
B=N\operatorname{Var}_J\sum_L p_L u_L .
$$
The disorder average here weights samples equally. At finite $N$ this is an exact decomposition when state labels are available. A half squared difference of two independent thermal draws with the same labels gives $T$. With independently redrawn labels at the same disorder it gives $T+A$. The variance of sample means is $B$. These identities specify how to compare the saddle and simulation.

## Hessian and continuation

For unordered off-diagonal coordinates the exponent per spin is
$\log\det Q/2+\beta^2\sum_{ab}Q_{ab}^p/4$.
Let $R=Q^{-1}$. Its negative Hessian is
$$
H_{ab,cd}=R_{ac}R_{bd}+R_{ad}R_{bc}
-\delta_{ab,cd}\beta^2p(p-1)Q_{ab}^{p-2}/2.
$$
Set $q_0=0$ and $q_1=q$. Then $R$ has block entries $u I+v{\bf1}{\bf1}^t$ with $u=1/(1-q)$, $v=-qu/(1-q+mq)$. For an integer number of replicas divisible by block size $m$, intra-block pairs and each distinct unordered pair of blocks decouple **before** continuation. There is no multiplicity of spectator blocks in a fixed-entry inverse. Continue the resulting entries to replica number zero and $0<m<1$, with
$$
p\beta^2 q^{p-2}(1-q)(1-q+mq)/2=1,\quad
m^2\beta^2 q^p/2+\log[(1-q)/(1-q+mq)]+mq/(1-q+mq)=0 .
$$
These are stationarity in $q,m$ after dividing by replica number. Use the stable high-$q$ branch. This is the intermediate fixed-breakpoint inverse, before the state free-energy constraint below.

For two pairs in one block let $G_1,G_2,G_3$ denote inverse entries for equal pairs, one shared replica and no shared replica. The corresponding Hessian entries are $a=(u+v)^2+v^2-\beta^2p(p-1)q^{p-2}/2$, $b=uv+2v^2$, $c=2v^2$. Counting intermediate unordered pairs in $HG=I$ gives
$$
\begin{pmatrix}
a&2(m-2)b&{m-2\choose2}c\\
b&a+(m-2)b+(m-3)c&(m-3)b+{m-3\choose2}c\\
c&4b+2(m-4)c&a+2(m-4)b+{m-4\choose2}c
\end{pmatrix}G=(1,0,0)^t .
$$
For instance in the last row four intermediate pairs join one index of each disjoint pair. The binomial coefficients are polynomials. In the low sector $p\ge3$ makes the energetic diagonal vanish. The inverse for one block pair is $Q_{\rm block}\otimes Q_{\rm block}$, giving $(1,q,q^2)$ in place of $(G_1,G_2,G_3)$. Distinct block pairs have zero connected entry, even when they share one entire block.

## Conditioning the high block

Use the saddle approximation in which the common state mark and log state weight have Gaussian fluctuations in the ensemble tilted by the block size $m$. For one block, with $r=1-q,\ s=r+mq$, the log generating function per spin before optimizing $q$ is
$$
 f(q,m)=\tfrac12[(m-1)\log r+\log s]+\tfrac{\beta^2}4[m+m(m-1)q^p].
$$
Indeed $r,s$ are its transverse and longitudinal Gram eigenvalues. Let $\Phi(m)=f(q(m),m)$ where $f_q=0$. Differentiating gives $q'=-f_{qm}/f_{qq}$ and $\Phi''=f_{mm}-f_{qm}^2/f_{qq}$. In the tilted sum of weights $\sum_\alpha e^{m X_\alpha}$, $X_\alpha$ is the log partition weight of state $\alpha$. The latter curvature is $\mathrm{Var}(X)/N$ and $q'$ is $\mathrm{Cov}(u_\alpha,X)$ by differentiation, with $u_\alpha$ the state overlap mean. Here the mark itself is assumed independent of the tilt at fixed state. Use these relations on the smooth tilted branch approaching the static edge.

At the zero-complexity edge assume that after deterministic centering the relevant log weights fluctuate on an order-one scale in second moment. At scale $\sqrt N$ their fluctuation is then fixed. Equivalently, allow the conjugate breakpoint to adjust when the free energy is fixed. Gaussian conditioning subtracts the same $C=(q')^2/\Phi''$ from all three high-block entries, since the weight couples equally to every pair. The thermal difference is unchanged. This conditional saddle step assumes validity of the joint Gaussian projection at the edge and absence of an independent sample-wide overlap mark. [Subag and Zeitouni](https://arxiv.org/abs/1509.03098) concern extremal critical values of the Hamiltonian. Their theorem motivates the scale and does not prove these finite-temperature hypotheses.

To check the cancellation put $k=m(m-1)/2$. At the saddle
$$
 f_{mm}=q^2/(prs)-q^2/(2s^2),\quad f_{qm}=kq^2/(rs^2),\quad
 f_{qq}=k[(p-2)/(rs)-q/(r^2s)+q(m-1)/(rs^2)] .
$$
For $L=a+2(m-2)b+{m-2\choose2}c,\ D=a+(m-4)b-(m-3)c,\ R=a-2b+c$, substitution into the inverse system gives
$$
 G_3=(1/L-1/R)/k-4(1/D-1/R)/(m(m-2))
 =\frac{f_{qm}^2}{f_{qq}(f_{qq}f_{mm}-f_{qm}^2)}=C.
$$
The first equality follows by projecting pair space onto constants, centered sums of endpoint functions and the orthogonal remainder. For disjoint pairs those first two projection entries are $1/k$ and $-4/[m(m-2)]$. The latter follows by multiplying the pair-vertex incidence matrix on both sides of the centered vertex projection and dividing by $m-2$. The last equality uses the saddle equation eliminating $\beta^2$. See the [symbolic simplification](identity.py) for nonsingular branches and [numerical check](condition.py) with [output](condition.txt). Low-block mean overlap is identically zero on the branch, so its tilt derivative vanishes and this projection leaves the low covariance unchanged.

## From replicated patterns to physical variances

The following step states explicitly the marking assumption of the Gaussian 1RSB calculation. Conditional second moments at a fixed partition of any finite set of replicas are the **conditioned** entries above, independently of additional spectator occupancies, and centered first moments vanish at fluctuation scale. For disjoint thermal replicas with the same labels, this makes the variance of the state-pair mean $G_3-C=0$ (or $q^2$), with zero covariance between different labels. Thus a nonzero collision probability contributes to the normalized disorder variance only in the low sector. One may equivalently impose the second moments conditionally on the weights. In the replica interpretation, extra independent replicas test polynomial functions of the weights by their block coincidences. Passing from such polynomial tests to inverse sector masses requires uniform integrability of the conditioned second moments. This is an assumption when applying the formal prediction to finite-size sequences with rare small sector masses.

With $(g_1,g_2,g_3)$ the appropriate triple, one obtains
$$
(T,A,B)=(g_1-g_3,\ (1-c_L)g_3,\ c_Lg_3),\qquad
c_L=\mathbb E_J\sum_L p_L^2.
$$
Indeed two independent conditional draws collide in the label with probability $c_L$ and only then contribute a connected entry. The middle inverse entry instead measures reusing a *thermal replica*. Within a state the variance of the conditional mean with one thermal endpoint fixed is $g_2-g_3$ and the two-endpoint degenerate remainder is $g_1-2g_2+g_3$, by subtracting the two independent one-endpoint projections.

For clarity, fixing one replica, the continued probability that replica two shares its block is $(m-1)/(n-1)\to1-m$. More generally the next replica joins an occupied block of size $l$ with probability $(l-m)/(k)$ after $k$ replicas, or starts a new block with probability $bm/k$ for $b$ occupied blocks. This follows by continuing the remaining slot counts and gives the Poisson–Dirichlet law $PD(m,0)$. In the Poisson representation of the weights, the unnormalized jumps have intensity proportional to $x^{-1-m}dx$. Squaring the jumps and renormalizing gives $PD(m/2,0)$, hence $c_+=1-m/2$. For different states
$$
c_-=\mathbb E {2(S^2-\sum_i w_i^4)\over(1-S)^2}.
$$
The code evaluates this bounded expectation by size-biased stick breaking, with independent fractions $\operatorname{Beta}(1-m,jm)$ at step $j$. Truncation leaves the missing tail in the denominator as infinitesimal distinct labels. The two cutoffs are a sensitivity check, not a deterministic error bar. If instead the state is chosen by a single equilibrium anchor, $c_+=1-m$. If one pools all high pairs across samples before conditioning one also reweights disorder by $S$. Those protocols answer different questions.

## Numerical check, $p=3,T_{\rm bath}=0.4$

The saddle gives $q=0.77961,m=0.51363$ with positive replicon 5.971. The intra triple is $(0.59591,0.33092,0.23340)$. Here $q^\prime=.31097$, $\Phi^{\prime\prime}=.41434$ and $C=.23340$. The high-sector $(T,A,B)$ prediction becomes $(.36252,0,0)$. The original fixed-m program line $(.36252,.05994,.17346)$ is an unconditioned diagnostic only. The low sector gives $(0.39220,0.48396,0.12384)$ using $c_-\simeq0.20375$ (Monte Carlo standard error 0.00142).

The finite test uses the full Gaussian cubic polynomial on radius $\sqrt N$. For sorted triples, independent coefficients have variance equal to the permutation multiplicity divided by $2N^2$, including repeated indices, yielding exactly the requested covariance. Two independent parallel-tempering ladders per disorder sample use ten inverse temperatures from 2.5 to 0.45. An isotropic Gaussian step followed by projection to the sphere has symmetric proposal density since it depends only on the angle between old and new vectors. Both the Metropolis and alternating neighbor exchange steps preserve the product Gibbs law. Each step uses eight moves per temperature and an exchange sweep. After 800 discarded steps, keep 400 configurations per ladder at spacing four. There are 18 disorder samples at each size. Mean absolute differences of run energies per site are 0.0107 and 0.0063. These diagnostics do not certify mixing.

For pair statistics take the cross product of the ladders, thresholding at 0.45 within each sample. The operational four-replica estimate uses two configurations per ladder, separated by over 35 stored steps within each ladder. Require 1,3 and 2,4 to be high. Require all four cross-label comparisons to match the chosen sector. Average $N(Q_{12}-Q_{34})^2/2$ over the accepted quartets. This pools accepted quartets, measuring the block-pattern prediction under the spectator-independence assumption. At finite size this label proxy incurs selection bias.

|sector and size|$T$ quartet|$T+A$ within sample|$B$ across samples|
|---|---|---|---|
|high 14|0.116|0.181|0.034|
|high 24|0.146|0.266|0.054|
|high conditioned saddle|0.363|0.363|0|
|low 14|0.384|0.521|0.112|
|low 24|0.379|0.645|0.328|
|low saddle|0.392|0.876|0.124|

The low-sector thermal estimate agrees at this threshold, but the high-sector test clearly falls short. At $N=24$ its thermal estimate moves from 0.201 to 0.109 as the threshold moves from 0.35 to 0.55. The low-sector disorder estimate has jackknife error about 0.170 even at the middle threshold. Thus these runs test the dictionary without establishing asymptotic convergence. Larger sizes, genuine state sampling and control of the rare-sector normalization would be needed for a strong quantitative confirmation. The [output](trace/check.txt) gives delete-one-disorder jackknife errors, with no correction for finite run length.

See [the motivating paper](https://arxiv.org/abs/2202.07560). Reproduce with `python3 verify.py` and a C++17 compiler named `g++`. The program compiles `sphere.cpp` in a temporary directory. Leave `SAMPLE_FILE` unset for fresh simulation.
