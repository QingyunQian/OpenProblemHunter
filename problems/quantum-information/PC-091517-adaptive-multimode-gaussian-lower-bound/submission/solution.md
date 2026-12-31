# PC-91517 · The n log log E lower bound holds even for centered pure Gaussian states

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does adaptive Gaussian tomography require a factor of the mode count in its energy cost?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091517/)

**Full solution**

Yes, even restricting the unknown input to centered pure states. With $B=\log\log E$, for every fixed $0<\epsilon<1$ the liminf of $N_\epsilon/(nB)$ is at least $1/\log 4$. In fact below any strictly smaller positive coefficient the average success probability tends to zero under an explicit pure-state prior. This holds already for $n,B\to\infty$ with $\log\log(n+3)=o(B)$, and covers adaptive joint Gaussian measurements, arbitrary batch sizes and stopping.

This resolves the pure-input question left open in #15635. My proof controls two families of projections of the latent position samples, then pays for their random conditioning by a fractional moment. No Gaussian assumption on the estimate is needed. Optimality of the numerical coefficient is open.

## 1. Statement and strategy

The answer is **yes, even on centered pure states**. Write $N_\epsilon^{\rm pure}$ for the same minimax budget with the input restricted to centered pure Gaussian states and with arbitrary output states. For $n,B=\log\log E\to\infty$ such that $\log\log(n+3)=o(B)$ we prove
$$
 \liminf \frac{N_\epsilon(n,E)}{nB}
 \ \ge\ \liminf\frac{N_\epsilon^{\rm pure}(n,E)}{nB}
 \ \ge\ \frac{1}{\log 4}\qquad(0<\epsilon<1).
$$
More precisely, fix $0<c<1/\log4$. For any protocol with $N=\lfloor c n B\rfloor$ copies as its worst-case budget, success probability averaged over the prior in §2 tends to zero. The problem's regime implies the growth conditions above. All logarithms are natural.

The earlier [submission #15635](https://github.com/OpenRSI-Foundation/physics-commons/issues/15635) proves the mode factor for mixed-allowed inputs using a target mode with nuisance coefficients and displaced spectators. It explicitly leaves the pure restriction open. There are common ingredients, including compensating perturbations against recently sampled positions and a resolvent estimate. Here all modes together form a pure state with a full symmetric shear. I use a second family of variations that frees one batch at a time, obtaining a closed recursion for a fractional moment. See the end for the prior-work and timing note.

The one-mode result of Chen et al. controls the growth of information by averaging a single measurement over a hidden rotation. Here the hidden variable is a real symmetric **matrix**. A direct iteration over adaptive measurements would lose the desired factor of $n$. Instead group consecutive batches into blocks. Even inside a block the chosen seed and batch size may use all previous classical outcomes.

For each measurement we have a positive matrix quantifying sensitivity, with a bounded scalar primitive for its trace in any data-independent positive direction. We will integrate its derivative against a history density. In a block prefix with fewer than $n$ earlier copies, a matrix perturbation which annihilates every earlier latent position vector in the block costs nothing in those earlier likelihoods. This controls sensitivity on the orthogonal complement of their span. We then omit one earlier batch at a time from the annihilation requirement. The cost of this omission is bounded by the **first** estimate. The resulting projections control all directions, with a random factor that has a polynomial second moment. Using a fractional moment avoids having to differentiate that random factor.

## 2. Prior and observation law

Set $\delta=n/E<1$ and take a real symmetric $n\times n$ matrix $H$ with independent upper-triangular coordinates of density $n f(nh)$, where $f$ is the probability density proportional to $(1-u^2)^2$ on $[-1,1]$ and zero off it. Write $\varpi$ for this prior. Its log derivative has polynomial first absolute moment, since $\int |f'|<\infty$. Also $\|H\|_{\mathrm{op}}\le1$. Here $H$ denotes the unknown matrix, distinct from the energy operator in the question. Take the pure state with position wavefunction
$$
 \psi_H(q)=(\delta/\pi)^{n/4}
 \exp(-\delta |q|^2/2+i q^\top H q/2),
$$
Its centered Wigner law, after multiplying both position and momentum coordinates by $\sqrt{2\delta}$, is
$$
 (x,Hx+\delta z),\qquad x,z\ {\rm independent}\ N(0,I_n).
$$
This follows either by the Gaussian Fourier integral or by the momentum shear of a squeezed vacuum. The energy is $(n+\operatorname{tr} H^2+n\delta^2)/(4\delta)\le E$.

We use the joint Gaussian measurement convention of Chen et al., §4, with position coordinates ordered first and copies grouped inside each half. In these units the observation on $m$ copies is the concatenated Wigner sample plus independent Gaussian noise of covariance $M$ satisfying $M+i\delta\mathcal J\succeq0$, with $\mathcal J$ the standard symplectic matrix. Thus the covariance convention in the reference, in which vacuum covariance is the identity, becomes $M=\delta W$ for their seed $W$. Known translations and changes of output coordinates can be undone or simulated classically. It suffices to consider finite pure seeds. Indeed by Williamson reduction every finite seed dominates a pure one, and the difference is independent classical noise. All auxiliary randomness can be drawn in advance and fixed for the proof. Ideal homodyne limits are addressed in §8.

Let $d=nm,\ F=I_m\otimes H,\ L=\binom{I_d}{F},\ J=\binom{0}{I_d}$. For a batch write
$$
 Y=Lx+\eta,\quad x\sim N(0,I_d),\quad \eta\sim N(0,Q),\quad
 Q=M+\delta^2 JJ^\top,\quad C=LL^\top+Q.                      \tag{1}
$$
Here $x$ stacks the $m$ latent positions and is independent of $\eta$. Neither variable is given to the protocol. At each node $d$ and the whole seed may depend measurably on the outcome history. Conditional on $H$ and this history, $Y\sim N(0,C)$. The use of $C$ in place of the conditional covariance $Q$ in §3 will be important.

Write a pure seed as
$$
 M=\begin{pmatrix}P&P Z\\ ZP& ZPZ+\delta^2P^{-1}\end{pmatrix},
 \qquad P\succ0,\quad Z=Z^\top .
$$
The parametrization follows from $M\mathcal J M=\delta^2\mathcal J$ by taking the upper-left block to be $P$. In particular, $P,Z$ need not be block diagonal across copies. Set $D=P(I+P)^{-1}$. The Schur complement of the upper-left block in $C$ is
$$
 S=(F-Z)D(F-Z)+\delta^2 D^{-1},\qquad J^\top C^{-1}J=S^{-1}.    \tag{2}
$$
For instance the noise-free part of the momentum is $Z$ times the observed position plus $(F-Z)x$, and the conditional covariance of $x$ given the observed position is $D$.

For a real symmetric $K$ put $K^{[m]}=I_m\otimes K$ and
$$
 R(K)=\operatorname{tr}(S^{-1}K^{[m]}),\qquad R=R(I_n).
$$
This is positive on positive semidefinite matrices and $R\le d/\delta^2$. For a projection $K$, the Frobenius norm squared of $C^{-1/2}J K^{[m]}$ equals $R(K)$. The key primitive is
$$
 \Phi(H)=\operatorname{tr}\arctan\big(D^{1/2}(F-Z)D^{1/2}/\delta\big).
$$
For fixed seed,
$$
 |\Phi|\le \pid/2,\qquad \partial_K\Phi=\delta R(K).    \tag{3}
$$
Indeed differentiate the trace of a scalar spectral function and cycle the two square roots around the inverse of $I+(D^{1/2}(F-Z)D^{1/2}/\delta)^2$. In this trace the gradient with respect to $F$ is $\delta D^{1/2}(\delta^2 I+D^{1/2}(F-Z)D(F-Z)D^{1/2})^{-1}D^{1/2}=\delta S^{-1}$. This identity is valid at repeated eigenvalues as well, by polynomial approximation of the derivative on a compact spectral interval followed by integration. Here $\partial_K$ means the derivative under $H\mapsto H+tK$, in symmetric coordinates. No transposed copies occur. The repeated perturbation $I_m\otimes K$ is positive for positive $K$.

## 3. Two ways to charge a history derivative

In estimates below $\mathcal P$ denotes an upper bound by a polynomial in $n,N+1$ with absolute coefficients and degree, independent of $\delta$, the protocol and the block number. It may increase from one inequality to the next. We specify the iteration separately to keep polynomial factors under control.

Fix a prefix of observations and consider the density at these **fixed** outcomes. Thus no derivative ever acts on the measurement choices. For each earlier batch $i$ write $x_i,Y_i,R_i$ etc. for (1)–(3) and put $z_i=C_i^{-1/2}Y_i$. Its conditional law given $H$ and the preceding history is standard normal. If we use the marginal density of $Y_i$, the absolute log derivative in any direction $\|K\|_{\rm op}\le1$ is bounded by
$$
 (|z_i|^2+\sqrt{d_i})\sqrt{R_i}.                              \tag{4}
$$
Indeed $L_i'=J_i K^{[m_i]}=:A$, $C_i'=AL_i^\top+L_i A^\top$. In the Gaussian log derivative the two terms after symmetry are a quadratic form and a trace of $C_i^{-1/2}AL_i^\top C_i^{-1/2}$. Use $\|L_i^\top C_i^{-1/2}\|_{\rm op}\le1$ and $\|C_i^{-1/2}A\|_F\le\sqrt{R_i}$. The trace bound uses rank at most $d_i$.

Alternatively retain $x_i$ in the density. Then it is a product of the standard normal density at $x_i$ and the $Q_i$-density at $Y_i-L_ix_i$. If $K$ annihilates all $m_i$ columns of the $n\times m_i$ position matrix obtained by unstacking $x_i$, the $H$ derivative of this factor is zero. If we must pay for one such batch, we take $K$ an orthogonal projection independent of $H,x_i$ at fixed outcomes and fixed other latent vectors. Use the vector field with components
$$
 \dot H=K,\qquad \dot x_i=u=-L_i^\top C_i^{-1}A x_i .            \tag{5}
$$
The divergence against the joint density divided by that density (including the ordinary divergence of $u$) is
$$
 \begin{aligned}
 &-x_i^\top u+(Y_i-L_i x_i)^\top Q_i^{-1}(A x_i+L_i u)
                      -\operatorname{tr}(L_i^\top C_i^{-1}A)\\
 &\hspace{1cm}=Y_i^\top C_i^{-1}A x_i-\operatorname{tr}(L_i^\top C_i^{-1}A).
 \end{aligned}                                                \tag{6}
$$
This uses $I-L_i L_i^\top C_i^{-1}=Q_i C_i^{-1}$. Its absolute value is at most
$$
 (|z_i|\,|x_i|+\sqrt{d_i})\sqrt{R_i(K)}.                       \tag{7}
$$
In particular we get the **marginal** sensitivity in this cost despite retaining the latent vectors. The trace in (6) accounts for the change of the latent Gaussian coordinates.

## 4. The two prefix estimates

Let $h=n-10$ for sufficiently large $n$. Assign a batch to block $b$ if the number $s$ of copies consumed **before** it starts satisfies
$$
 (b-1)h\le s<bh.
$$
The block number is known before the outcome. No measurement is split. The final batch of a block may be arbitrarily large within the total budget and blocks may be skipped. There are at most $\lceil N/h\rceil$ block indices to consider since $s\le N-1$. For any target, the number of earlier copies in its own block is the difference of two starting counts in the same interval and is strictly less than $h$.

For a batch $t$ let $b(t)$ be its block number. Missing batches have zero contribution in all sums. Put
$$
 A_b=1+\mathbb E\sum_{b(i)\le b} R_i^{2/3},\qquad A_0=1.           \tag{8}
$$
All expectations include the prior. At a target batch $t$, collect the latent position columns in **earlier batches of its own block** into the matrix $X$ of size $n\times k$. Thus $0\le k<h$, regardless of the size of $t$. Define the following orthogonal projections in $\mathbb R^n$:

* $K_0(t)$ projects off the span of all columns of $X$.
* For each earlier batch $j$ in the same block, $K_j(t)$ projects off the span of all columns of $X$ **except** the columns from $j$.

If $k=0$, $K_0(t)=I$. Let
$$
 B_b=\mathbb E\sum_{b(t)=b} R_t(K_0(t)),\qquad
 U_b=\mathbb E\sum_{b(t)=b}\left[R_t(K_0(t))+\sum_{j<t:\ b(j)=b} R_t(K_j(t))\right].
$$
We claim
$$
 \begin{aligned}
 B_b &\le \mathcal P\,\delta^{-1} A_{b-1}^{3/4},\\
 U_b &\le \mathcal P\,\delta^{-1}(A_{b-1}^{3/4}+B_b^{1/2}).
 \end{aligned}                                                 \tag{9}
$$

Here are details to justify adaptivity in (9). Fix the target ordinal $t$ and the event that it exists and is in block $b$. Integrate only up to **just before** this measurement. At each fixed outcome history the event is fixed, as are the preceding block boundaries and the target seed. For variable batch sizes one may partition the outcome domain by the realized size sequence. Integrating the prefix density over these disjoint branches is the usual iterated integral of the adaptive experiment. Bounds below are for these integrals summed over branches, with their indicators retained or dropped in a nonnegative expectation. No factor counting possible size sequences is needed.

The prefix density in use is $\varpi(H)$ times the marginal Gaussian likelihoods for previous blocks, times the joint densities of $(x_i,Y_i)$ for earlier batches of the current block. For $K=K_0(t)$ integrate $\partial_K\Phi_t$ by parts in $H$ against this density. With all $x_i,Y_i$ fixed, $K$ is constant in $H$. By construction every joint factor in this block has zero derivative. Equation (3) and the bound on $\Phi_t$ charge $\delta R_t(K)$ only to derivatives of the prior and earlier blocks. The prior costs at most $\mathcal P$ after integration, by its compactly supported product density and $|K_{ij}|\le1$. For an earlier-block factor use (4). Hölder's inequality with exponents $4$ and $4/3$ costs at most
$$
 \mathcal P\left(\mathbb E[{\bf1}_{b(i)<b} R_i^{2/3}]\right)^{3/4},
$$
since the fourth moment of $|z_i|^2+\sqrt{d_i}$ on reaching the batch is polynomially bounded. The indicator is understood to require that the batch exists. This estimate uses the unconditional Gaussian moment at the time of that observation, even if subsequent choices select unusual values. Summation over at most $N$ earlier factors and $N$ targets proves the first inequality.

Next take $K=K_j(t)$. Use the same integration by parts with (5) in batch $j$ as the only additional component of the vector field. The projection depends only on other batches' latent vectors at fixed outcomes. Thus it is constant in the two variables being differentiated, $H,x_j$. The target primitive has no $x_j$ dependence at fixed outcomes. The other current-block factors are annihilated as before. Earlier-block marginal factors do not involve $x_j$. The additional cost after (6)–(7) is at most
$$
 \mathcal P\left(\mathbb E[{\bf1}_{b(j)=b} R_j(K_0(j))]\right)^{1/2}
 \le\mathcal P B_b^{1/2}.
$$
Indeed the range of $K_j(t)$ lies in the range of $K_0(j)$, since all in-block columns preceding $j$ are among the columns annihilated. Use positivity of $R_j(\cdot)$ and Cauchy–Schwarz. The factor $|z_j|\,|x_j|+\sqrt{d_j}$ has polynomial second moment by Gaussian fourth moments, with no independence required between $x_j$ and $z_j$. This proves the second inequality after summation.

The integrations by parts can first be done at fixed outcomes and fixed latent vectors other than the one being varied. The prior vanishes at its boundary. For fixed finite seeds the $x_j$ boundary term vanishes by Gaussian decay, since (5) is linear in $x_j$ and $H$ has compact support. After combining the divergence terms as in (6), absolute integrability follows from the displayed moment estimates and $R_i\le d_i/\delta^2$. Thus this argument does not require bounds on the conditioning of the adaptively selected seeds.

## 5. From projections to all directions

For $k>0$ write $G=X^\top X$ and $W=1+\operatorname{tr}(G)\operatorname{tr}(G^{-1})$. With probability one all relevant $X$ have independent columns in the linear algebra sense. We have
$$
 I_n\preceq W\left(K_0(t)+\sum_j K_j(t)\right).                \tag{10}
$$
Indeed for any $v$ write $(I-K_0(t))v=Xc$. For a group of indices belonging to batch $j$, the corresponding subvector $c_j$ is obtained by those rows of $G^{-1}X^\top$ applied to $v$. They kill every column from the other groups, so the input can be replaced by $K_j(t)v$. Thus $|c_j|\le\|G^{-1}X^\top\|_{\rm op}|K_j(t)v|$. Summing squares, multiplying by $\|X\|_{\rm op}^2$ and adding $|K_0(t)v|^2$ gives (10). Take $W=1$ when $k=0$.

For completeness, pre-draw $N$ independent standard normal $n$-vectors for all latent positions. Any $X$ used in (10) is a contiguous interval of this array, selected possibly with bias by the protocol. For a **fixed** interval of length $1\le k<h$, each diagonal entry of $G^{-1}$ is the reciprocal squared distance of its column to the span of the others by the Schur complement. The squared distance has law $\chi^2_{n-k+1}$ by conditioning on the others. Its inverse fourth moment is the reciprocal of
$\prod_{\ell=1}^4(n-k+1-2\ell)$ by the gamma integral, since $n-k+1\ge12$. Hence $\operatorname{tr}(G^{-1})$ has polynomial fourth moment, using $(\sum a_i)^4\le k^3\sum a_i^4$ for nonnegative $a_i$. The same holds for $\operatorname{tr}(G)$ by its chi-square law. Cauchy–Schwarz bounds the second moment of $W$ by $\mathcal P$. The maximum over all such intervals has polynomial second moment by summing over at most $N^2$ intervals. This also justifies the almost sure rank assertion and avoids assuming an unbiased distribution for selected positions.

Apply the positive functional $R_t(\cdot)$ to (10). If $V_t$ denotes the summand in $U_b$, then $R_t\le W V_t$. Hölder gives, with the target indicator included,
$$
 \mathbb E[{\bf1}_{b(t)=b}R_t^{2/3}]
 \le(\mathbb E W_{\max}^2)^{1/3}
       \left(\mathbb E[{\bf1}_{b(t)=b} V_t]\right)^{2/3}.
$$
In particular $A_b\le A_{b-1}+\mathcal P U_b^{2/3}$. The frame weight was used only here, outside the integration by parts.

## 6. Iteration

Substitute (9). With a fixed polynomial $P_*\ge 2$, uniform at every step,
$$
 A_b\le A_{b-1}+P_*\left(\delta^{-2/3} A_{b-1}^{1/2}
                          +\delta^{-1} A_{b-1}^{1/4}\right).       \tag{11}
$$
Consequently
$$
 A_b\le (1+2P_*)^b\,\delta^{-a_b},\qquad
 a_b=\tfrac43(1-4^{-b}).
$$
This follows by induction since for $0\le a\le4/3$ the maximum of $a,\,2/3+a/2,\,1+a/4$ is $1+a/4$. It is the number of **blocks** in this exponent that yields the mode factor.

## 7. From success to a terminal derivative

Fix all upper-triangular coordinates except $H_{11}$ and fix the transcript, including any private randomness. Two candidates separated by $u$ in that coordinate have squared overlap
$$
 |\langle\psi_H,\psi_{H+u e_1e_1^\top}\rangle|^2
   =(1+u^2/(4\delta^2))^{-1/2}
$$
by a one-dimensional Gaussian integral. For an arbitrary output density operator $\sigma$, every successful candidate has $\langle\psi_H,\sigma\psi_H\rangle\ge r:=1-\epsilon$ by applying the trace-distance bound to its rank-one projector. Put $L_*=8/r^2$. In any collection of $M$ successful candidates spaced at least $L_*\delta$ apart on this fiber, all off-diagonal Gram entries have modulus at most $\sqrt{2/L_*}=r/2$. Hence
$$
 Mr\le\operatorname{Tr}\left(\sigma\sum_{j=1}^M|\psi_j\rangle\langle\psi_j|\right)
 \le\left\|\sum_{j=1}^M|\psi_j\rangle\langle\psi_j|\right\|_{\rm op}
 \le 1+(M-1)r/2,
$$
using the row-sum bound on the Gram matrix, which has the same nonzero eigenvalues as the sum of projections. Thus $M\le2/r$. A maximal such family covers the successful set by intervals of radius $L_*\delta$ about its members, giving a total length bound $C_\epsilon\delta$. This also handles errors arbitrarily close to one, provided they are fixed.

On each such fiber the supremum of the joint prior and transcript density is bounded by the integral of its absolute $H_{11}$ derivative since it vanishes outside a compact interval. Use the **marginal** transcript likelihood. At fixed outcomes all stopping and choice indicators are independent of $H$. Integrating the derivative bound over all fibers and transcripts, (4) and the same Hölder estimate as in §4 give
$$
 \Pr(\text{success})\le C_\epsilon\mathcal P\,\delta A_\ell^{3/4}
 \le C_\epsilon\mathcal P(1+2P_*)^{3\ell/4}\,\delta^{4^{-\ell}},   \tag{12}
$$
where $\ell=\lceil N/h\rceil$ bounds the block index. There is no cost for the number of branches since we integrate the joint density times its absolute score.

Here $\ell\le(c+o(1))B$, and $\log n=\exp(o(B))$ by the hypothesis. Consequently
$$
 4^{-\ell}\log(1/\delta)\ge\exp\big((1-c\log 4-o(1))B\big)
$$
since $\log(1/\delta)=\exp B-\log n$. The logarithm of the prefactor in (12) is $O_\epsilon((1+B)\log(n+N+2))=\exp(o(B))$. Thus (12) tends to zero. In particular $n^2=o(B)$ suffices without the problem's extra upper bound on $\log B$.

## 8. Ideal measurements and conclusion

The finite-seed bound is uniform. For the homodyne limit in the stated model, retain only the measured quadratures, replacing them by the same quadratures with independent positive Gaussian noise tending to zero, implemented by finite squeezing on the measured coordinates and discarding their partners. At each fixed history and parameter the resulting distributions converge in total variation since the measured covariance is positive definite. The same applies to partial homodyne together with finite seeds in other modes.

More generally, suppose a Gaussian readout is presented as a fixed linear map $T$ at that history, with additive noise covariance $V$ and $V+i\delta T\mathcal J T^\top\succeq0$ in the above units. Known offsets can be omitted. Such a readout can also be approximated by postprocessing a finite seed. Discard deterministic output directions in $\ker V\cap\ker T^\top$ and restore them exactly. On the remaining space the output covariance is strictly positive. To approximate, take a real covariance $M$ whose compression $TMT^\top$ is $V$ plus a small positive multiple of the identity if $T$ has full row rank. Indeed lift this perturbed form to $\operatorname{ran} T^\top$ by the isomorphism $T^\top$, and extend by a sufficiently large scalar on the orthogonal complement, with zero real cross block. The uncertainty inequality holds by the Schur complement because the first Hermitian block is strictly positive. For redundant rows rotate the output so $T$ has a full-row-rank part and zero rows. Add $\tau I$ to $V$, $\tau>0$. Sample the zero rows as independent-of-state classical Gaussian noise, subtract their linear prediction from the active rows and apply the same lift to the Schur complement of the zero-row covariance. Its Hermitian uncertainty inequality is strict by taking the identical Schur complement of $V+\tau I+i\delta T\mathcal J T^\top$. Restore the prediction after measurement. The approximations can be chosen measurably, for example using ordered Gram–Schmidt on independent columns and the first sufficiently large positive integer for the extension. This also covers purely classical readouts.

For each fixed $n,E,N$ replace the kernels of a protocol by such approximations, keeping the original classical decision rules. The total variation error on full transcripts is bounded by the sum of the one-step errors integrated against the **original** history distributions, by telescoping the kernels and contracting through all subsequent steps. Stop branches can be padded with dummy observations. Bounded convergence under the prior sends this sum to zero, with no continuity requirement on the decisions or the estimator. Thus the success bound survives these limits.

Since a worst-case guarantee of $2/3$ would also hold under the prior, this contradiction proves the lower bound in the question. Taking $c$ up to $1/\log4$ gives the stated liminf for centered pure inputs.


## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091517/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15275)

[S. Chen, W. Gong, Q. Ye and Z. Zhang, The log log jam in Gaussian state tomography, arXiv:2607.12983v1](https://arxiv.org/pdf/2607.12983v1), §3 (many-mode question), §4 (covariance and joint seed conventions), §§5–6 (adaptive information control and the one-mode lower bound). The argument here uses the Gaussian measurement model and proves its own history estimates.

## Previous submissions

[#15635](https://github.com/OpenRSI-Foundation/physics-commons/issues/15635) already answers the stated mixed-allowed problem, with constant $1/12$ for $\epsilon\le 1/12$. Its [proof](https://github.com/nikkilkuang/physics-commons-solutions/blob/2fe683627dde195d6508d58d12632b8dd49df6ac/PC-91517/solution/solution.md) leaves pure inputs open. My construction uses only centered pure states, gives a larger asymptotic constant, works for every fixed error below one and has a larger energy regime. I found #15635 at the pre-submission check after preparing my initial pure-state proof. The comparison and the sharpened bounds below were written afterwards.
