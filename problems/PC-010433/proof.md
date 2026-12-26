# Centering the CNT ensemble at the middle time

Let $L_N=\log N/\log\lambda$. Write $h$ for the classical entropy rate of the specified finite partition, in nats. For the standard covariant cat quantizations specified below, I obtain, as $k\to\infty$,

$$
 \frac{H_N(k)}k\to h \quad(k\le L_N), \qquad
 \frac{h}{\log\lambda}\min(t,1)
 \le\liminf\frac{H_N(k)}{\log N}
 \le\limsup\frac{H_N(k)}{\log N}
 \le\min\left(1,\frac{th}{\log\lambda}\right)
$$

when $k/L_N\to t\in[0,\infty)$. For $t=+\infty$ use lower bound $h/\log\lambda$ and upper bound 1. In particular **all full-entropy partitions have the exact curve $\min(t,1)$**, including saturation for every later sequence, with no arithmetic restriction on the period. All sufficiently fine finite partitions are examples, proved below. The trivial partition has zero CNT throughout. For arbitrary intermediate-entropy partitions the bounds need not meet after $t=1$.

## Quantization hypotheses

Here is the precise correspondence used. Let $e_p$ be the torus characters in symplectic coordinates $e_p(x)=\exp(2\pi i\sigma(p,x))$. Assume

* Weyl operators with $W(p)W(q)=e^{i\pi\sigma(p,q)/N} W(p+q)$ in the irreducible $N$-dimensional torus representation, and exact Egorov $\Theta W(p)=W(Bp)$ for the hyperbolic integer symplectic matrix $B$.
* A positive unital anti-Wick map $\Gamma_N$ preserving integral under normalized trace $\tau_N$, with $\|\Gamma_N(e_p)-W(p)\|_{2,\tau_N}=o(1)$ for each fixed $p$. We use the classical map $T$ satisfying $e_p(Tx)=e_{Bp}(x)$, with time reversal harmless for partition entropy.

These are centered coordinates. A fixed character factor $\exp(2\pi i\sigma(p,c))$ in the second condition simply replaces the partition by its pullback under $x\mapsto x+c$ throughout. Use that translated entropy rate in this convention. If the stated small-window correspondence holds, the rates agree by taking a slowly growing $k$. The fine-partition result is independent of this translation.

For example, an anti-Wick map formed with frame vectors $W(\lfloor Nx\rfloor)\xi_N$ and measure $N\,dx$ meets the fixed-mode condition when $\langle\xi_N,W(p)\xi_N\rangle\to1$ for fixed $p$. Indeed the Weyl conjugation formula and the integral of a character on each grid cell show by discrete Fourier orthogonality that only the residue class $p\bmod N$ survives in the Weyl expansion of $\Gamma_N(e_p)$. Its coefficient on $W(p)$ is the conjugate fiducial expectation times the cell average of $e_p$ relative to the lower corner, tending to one. For the square-root binomial profile of [Benatti et al., Eqs. (18)–(19)](https://arxiv.org/pdf/quant-ph/0308069) recentered at its mean to within one lattice site, the position spread is $O(\sqrt N)$, hence fixed modulations have vanishing error. The squared norm of a one-site shift difference is bounded by the sum of absolute differences of neighboring probabilities up to a possible boundary twist (use a periodic shift gauge). This sum is at most twice the maximum mass by unimodality, hence $O(N^{-1/2})$. Fixed shifts follow by telescoping. Without recentering, the mean divided by $N$ tends to a half-period, giving just the character convention above. Fixed representation twists in the shift and clock generators contribute phases $O(1/N)$ for fixed labels.

## Ensemble formula and upper estimate

For an ensemble of the trace state indexed by a finite classical tuple $(I_j)_{j\in J}$ let $Y_j$ have the conditional marginal law from measuring the $j$th POVM on the corresponding ensemble element. The commutative-input CNT objective for this ensemble is
$$
 H(I_J)-\sum_{j\in J} H(I_j\mid Y_j).
$$
Indeed the single-map relative entropy terms are the mutual informations of $I_j,Y_j$, with the classical correction $H(I_J)-\sum H(I_j)$. Only the separate marginals are used. Merging unused indices and subadditivity of classical entropy give subadditivity across time blocks. A constant index allows a new time to be added at no cost. Common shifts do not change the supremum by trace invariance. We use also the problem's ceiling $\log N$.

For any fixed block of $b$ times the effects $\Theta^j\Gamma_N(1_C)$ differ in normalized Hilbert–Schmidt norm by $o(1)$ from $\Gamma_N(1_C\circ T^j)$. This holds for finite Fourier sums by the hypotheses, then for indicators by $L^2$ approximation and the unital positive map's Schwarz inequality on a commutative domain. The approximants admit a joint measurement by quantizing the common classical refinement. On any ensemble the total variation of the joint law $(I_j,Y_j)$ changes by $o(1)$ uniformly, since the sum over labels of absolute expectation errors for each effect is bounded by $\tau_N(|\Delta|)\le\|\Delta\|_{2,\tau_N}$. The change in mutual information is $o(1)$ uniformly even for large index sets. Apply the finite alphabet entropy continuity bound to $Y_j$ and conditionally to $Y_j|I_j$, averaging by concavity of the error bound.

For the joint approximating measurement with label tuple $Y$ the objective is bounded by $H(Y)$, because $\sum_j H(I_j|Y_j)\ge H(I_J|Y)$. Its trace distribution is exactly the classical refined law. Thus $H_N(b)\le H_{\rm cl}(b)+o(1)$. Block subadditivity with remainder at most $b\log|\mathcal P|$ and then $b\to\infty$ gives $\limsup H_N(k)/k\le h$ for every growing $k$.

## Lower estimate up to the entire logarithmic scale

The ensemble used in the supremum is free to differ from the quantizing frame. Take a normalized flat packet $\xi$ supported on a consecutive interval of length $\lfloor\sqrt N\rfloor$ centered at lattice position zero, in a periodic gauge. A shift by $d=o(\sqrt N)$ changes it by $O(\sqrt{|d|/\sqrt N})$ in norm, and a modulation by $e=o(\sqrt N)$ changes it by $O(|e|/\sqrt N)$. The Weyl phase $O(|de|/N)$ and representation twists vanish too. Consequently for $v_x=W(\lfloor Nx\rfloor)\xi$,
$$
 \langle v_x,W(p)v_x\rangle=e_p(x)+o(1)
$$
uniformly in $x$ and $|p|\le o(\sqrt N)$, with grid error $O(|p|/N)$. Weyl averaging gives $\int |v_x\rangle\langle v_x|dx=I/N$ exactly.

By a common shift, center $k$ measurement times about zero. For any fixed $\epsilon>0$ and $k\le(1-\epsilon)L_N$ their absolute values are at most $k/2+1$. Hence $|B^jp|\le C_p N^{(1-\epsilon)/2}$ for each fixed Fourier mode, even for the negative times. It follows that
$$
 \int \left|\langle v_x,\Theta^j\Gamma_N(1_C)v_x\rangle-1_C(T^jx)\right|dx=o(1)
$$
uniformly in the chosen times. Indeed the fixed-mode quantization error is unchanged by conjugation and integrated expectation errors are at most the normalized Hilbert–Schmidt norm. For the Fourier approximation of the indicator both classical and quantum errors are uniformly bounded by its $L^2$ error. Fix the approximant before taking $N$ large. No rate of boundary regularity is needed.

Group the packet ensemble by its **classical** itinerary, integrating the subnormalized density over each atom. This is a finite admissible CNT decomposition. Its label entropy is $H_{\rm cl}(k)$. At each time the observed cell predicts the corresponding itinerary label with error $o(1)$ uniformly, so Fano's bound gives conditional entropy $o(1)$ per time. Therefore $H_N(k)\ge H_{\rm cl}(k)-k\,o(1)$ throughout this strict window. Monotonicity, first keeping a fixed fraction $1-\epsilon$ and then letting it tend to one, proves the endpoint and both claimed lower bounds. This uses a different ensemble placement for a block than forward propagation from its first time.

## A concrete class with exact late saturation

If all cells have diameter less than $\delta$ with $2\delta<1$ and $(1+\|T\|)\delta<1$ (linear part for the operator norm), two points with the same forward itinerary have consecutive short difference lifts $z_j$ of length below $\delta$ satisfying $z_{j+1}=Tz_j$ for the linear part. The possible integer discrepancy has norm below one. In stable and unstable coordinates their initial separation is therefore at most $O(\delta)$ and $O(\delta\lambda^{-(k-1)})$ respectively. Each atom has area at most a constant times $\lambda^{-k}$. This gives $h\ge\log\lambda$ by the largest-atom bound. The established lower estimate at $L_N$ and the ceiling give the reverse inequality. Hence every such partition has the asserted exact curve, uniformly in the sense of arbitrary sequences of the time ratio, including $k\gg L_N$ below the quantum period.
