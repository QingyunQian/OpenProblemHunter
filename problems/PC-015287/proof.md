# Purification from one quadrature and one atomic Pauli component

**Result.** With the ideal observation and well-posedness assumptions in PC-15287 the answers are both yes, including at $\gamma=0$. The absolute continuity for the second assertion is on the complete observation record. We use no photon cutoff in the statement and no assumption that observations distinguish arbitrary pairs of states.

Write $P=i(a^\dagger-a)$, $Y=i(\sigma_--\sigma_+)$ and $N=a^\dagger a+\sigma_+\sigma_-$. The proof needs only a finite initial first moment. We first show that a failure of purification would give an indistinguishable two-dimensional subspace with good moment bounds, then rule one out.

## 1. Instrument and compactness

Use the instrument of the ideal filter. Over a fixed finite interval it takes an initial density $\rho$ to a positive trace-class-valued measure. Its trace gives the record law and the normalized conditional states are its trace densities. The unconditional map is trace preserving. Two features used below are worth specifying.

* With the entire record retained a pure initial state, also after adjoining an inert reference, has pure posterior almost surely. In the vacuum-field realization this is projection of a joint vector onto the Wiener representation of the homodyne field and the ordered-count-time representation of the other field. Both are scalar $L^2$ representations, so the remaining conditional object is a vector. Equivalently the unnormalized diffusive update acts on the ket with noise operator $-i\sqrt{2\kappa}a$, the no-count drift includes $-\gamma\sigma_+\sigma_-/2$, and a count acts by $\sqrt\gamma\sigma_-$. There is no averaging over an unobserved Kraus index. When using a unit-rate Poisson reference the usual scalar likelihood factors do not affect ranks. This argument is for the full unit-efficiency record.
* The posterior transition semigroup is Feller in trace norm. With a common dominating scalar measure for two instrument outputs, write their densities as $p\rho'$ and $q\sigma'$. The integrated trace norm of their difference is at most $\|\rho-\sigma\|_1$, by positivity applied to the Jordan parts of the input difference. In particular $\int p\|\rho'-\sigma'\|_1\le 2\|\rho-\sigma\|_1$ with arbitrary values on null sets. Together with the law bound this gives continuity for bounded Lipschitz tests and hence weak continuity. If initially defined only on finite-energy states the instruments extend by this same contraction to trace class. The pure-vector assertion extends by norm approximation, or by the field isometry. Ideal monitoring and the well-posed Markov evolution are the physical hypotheses of the question.

Let $F(\rho)=\operatorname{tr}\rho^2$. Purify the input with a reference $R$. Each conditional joint state stays pure, so the output purity equals that of the conditional reference state $\omega_y$. The reference average is unchanged. Thus for the transition $K_t$,
$$
 (K_t F)(\rho)-F(\rho)
   =\int \|\omega_y-\omega\|_2^2\,d\mathbb P_\rho(y)\ge0.
$$
This also identifies the equality case. In the input eigenbasis, the reference matrix entries for an event $E$ are the entries of the transposed effect weighted by square roots of the two eigenvalues. Equality forces the compression of every record effect to the support of $\rho$ to be its probability times the identity. In particular every unit vector in that support has the same record law through time $t$.

Expected excitation stays uniformly bounded. Exchange commutes with $N$, the drive contributes at most $\Omega/2$, and the two losses contribute $-2\kappa a^\dagger a-\gamma\sigma_+\sigma_-$. Thus the drift is at most $-2\kappa N+2\kappa+\Omega/2$. This expectation argument can first use $\min(N,L)$, with negative drift retained only for levels through $L$, and monotone convergence in the integrated balance. The bounded drive commutator for these truncations has norm at most $\Omega/2$. Applying the resulting integral inequality on all subintervals gives the uniform bound.

Sets of densities with bounded first moment are compact in trace norm. The spectral truncations have finite rank, the outside probability is uniformly small and the trace-norm truncation error is at most twice its square root. Lower semicontinuity gives closedness. Time averages of posterior laws are therefore tight. Any weak limit along times tending to infinity is invariant by the Feller property and the time-shift estimate for the averages. Its integral of $F$ equals the limiting expected purity, since that expectation is increasing and bounded.

Suppose this limit is below one. Invariance and the nonnegative identity above imply equality for almost every initial density of the invariant law, simultaneously for every positive **integer** horizon. These horizons cover all finite records. There is positive probability of rank at least two.

## 2. Tail control for possible indistinguishable states

The barycenter $\bar\rho$ of that invariant law is stationary for the unconditional evolution. Write $p_n=\operatorname{tr}\bar\rho\,1_{\{N=n\}}$. Use the flux across the cut $N\ge n$ for $n\ge2$. This test differs from the identity by a finite-rank operator. Loss moves down by one, and the only Hamiltonian term crossing the cut is the drive between $|g,n-1\rangle$ and $|e,n-1\rangle$. Positivity bounds that coherence by $\sqrt{p_{n-1}p_n}$. Therefore
$$
 2\kappa(n-1)p_n \le \Omega\sqrt{p_{n-1}p_n}.
$$
This factorial-square tail bound implies finite exponential excitation moments, also almost surely for the sampled densities by Tonelli. Choose a rank-at-least-two density with equality and such moments, and two positive-eigenvalue orthonormal eigenvectors $u,v$. Every vector in their span has these moment bounds. Every normalized superposition has the same law on every finite interval.

## 3. What the homodyne record identifies

For these superpositions alone, even after ignoring the count record, the law determines the expectation of
$$
 P^j,\qquad Y P^j,\quad j=0,1,\ldots .
$$

Here is a justification including the unbounded-operator step. Write $\mathcal L$ for the unconditional Heisenberg generator, $Z_t$ for the measured real homodyne current integrated with unit vacuum variance, and
$$
 \mathcal K O=\sqrt{2\kappa}\,i(a^\dagger O-Oa).
$$
For real $b$ and a polynomial observable $O$ the characteristic evolution has weak generator
$\mathcal G_b O=\mathcal L O+i b\mathcal K O-b^2O/2$.
Indeed multiply the conditional expectation by $\exp(i b Z_t)$ and use the diffusive product rule. The drift of $Z_t$ cancels the normalization term of the innovation, and the compensated jump has no continuous covariation. The formula also holds with a piecewise constant test coefficient and the exponential of its stochastic integral.

For bounded finite-number matrix units this is the weak filtering equation. To pass to polynomials truncate on both sides to $N\le L$. All matrices in the equation have bounded bandwidth in $N$ and entries bounded by a fixed polynomial in $1+N$ uniformly in $L$. Differences live beyond $L$ minus a fixed bandwidth. Integrated errors are bounded by unconditional polynomial tails, by positivity, $|\rho_{ij}|\le(\rho_{ii}+\rho_{jj})/2$ and modulus one of the characteristic weight. Those tails are uniformly small on compact time intervals. Indeed for the bounded tests $\min(N,L)^d$ the loss drift is nonpositive and the drive differences are bounded in expectation by $C_d(1+\langle\min(N,L)^d\rangle)$, by the same adjacent-entry estimate. Gronwall and monotone convergence give every required higher moment. This argument also gives continuity of the polynomial expectations at zero by finite-rank approximation.

In particular the record law determines the initial expectations of **every ordered word** $\mathcal G_{b_1}\cdots\mathcal G_{b_j} I$. One way to extract them is to take consecutive intervals with the indicated coefficients and differentiate once in each interval length at zero, starting with the last. The weak integral equation at the last endpoint replaces the terminal polynomial by its generator, with the preceding characteristic factor still present. Iteration is legitimate by the preceding bounds. Taking linear combinations with $b=0,1,-1$ makes both $\mathcal L$ and $\mathcal K$ available in every slot.

On a polynomial in $P$ direct commutation gives
$$
 \mathcal K f(P)=\sqrt{2\kappa}(P f(P)-f'(P)),\qquad
 \mathcal L f(P)=-\kappa P f'(P)+\kappa f''(P)-gY f'(P).
$$
For example $[a,P]=[a^\dagger,P]=i$ and the loss part is $\kappa(a^\dagger[f,a]+[a^\dagger,f]a)$. The atomic drive and decay commute with these quadrature tests. The first identity generates all powers by triangularity, starting from $I$. The second, applied to $P^{j+1}$, recovers $YP^j$ since $g>0$.

## 4. The two-dimensional obstruction

The spectral measures in $P$ are determinate here. For a vector $w$ in the chosen two-dimensional space, the expansion into ladder words gives
$\|P^k w\|\le 2^k\|(N+k+1)^{k/2}w\|$ by bounding each individual word on number states. Every such word shifts photon number by a fixed amount. An exponential $N$ moment bounds this by $C^{k+1} k^{k/2}$, sufficient for an everywhere convergent characteristic-function expansion. The same holds after projection onto either eigenspace of $Y$. Thus polarization of the recovered moments identifies the compressed spectral measures of $(I\pm Y)/2$ times every quadrature spectral projection. Each compression must be scalar.

In the momentum representation with the atom in a $Y$ basis these two matrix measures on $\operatorname{span}(u,v)$ have densities that are outer products of the corresponding two scalar wavefunction values $u_\pm(p),v_\pm(p)$, with the fixed quadrature scale absorbed into the coordinate. They have rank at most one almost everywhere. A scalar two-by-two matrix of this rank must vanish. Both measures would vanish, contradicting normalization. This rules out the invariant law with deficient purity. Hence expected purity tends to one and so does purity in probability.

## 5. Comparing priors on the same record

Initialize a third filter from the equally weighted mixture of the two priors. Its posterior is $p_t\rho_t+(1-p_t)\sigma_t$, with $p_t$ the classical posterior weight of the true prior. Its expected impurity tends to zero under the mixture law, and therefore also under the true law by domination. Under the true law $p_t$ tends almost surely to a value strictly between zero and one. Indeed twice the two weights are the restricted likelihood ratios against the mixture, bounded martingales converging to the full-record derivatives. The true derivative is positive true-almost surely and the alternative one is positive there by the stated absolute continuity.

The mixture impurity is at least $2p_t(1-p_t)(1-\operatorname{tr}\rho_t\sigma_t)$. Localizing the limiting weights away from zero with arbitrarily high true probability forces $\operatorname{tr}\rho_t\sigma_t\to1$ in true probability. Finally $\|\rho_t-\sigma_t\|_1\le2\sqrt{1-\operatorname{tr}\rho_t\sigma_t}$ by the fidelity inequality, or by averaging the pure-pair distance over spectral decompositions and using concavity of the square root. This proves the requested trace-norm conclusion.
