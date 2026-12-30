# Universal computation at fixed variance

**Partial result.** The conclusion holds for every fixed finite variance $\nu\ge0$ in the one-quadrature memory and gate model. The value one was an arbitrary normalization. No finite threshold is identified. Difference-mode syndrome outcomes are discarded. The separate homodyne outcomes for implementing logical gates still drive feedforward. This leaves noise in both quadratures during waits and gates unresolved.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This proves the restricted result for [PC-1735](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1735) in the [specified channel model](channels.md). The continuous pair of a block is $(Q,P)$ and the two packet states are $\phi_0,\phi_1$. We use the [noisy implementation estimates](gates.md).

## 1. Compilation on the collective oscillators

**Lemma.** On $m$ collective oscillators let $U$ be a unitary on a finite-dimensional subspace spanned by Schwartz functions, extended by identity on the complement. Given a finite-dimensional input subspace and any $\epsilon>0$, there is a finite ideal circuit of the following operations approximating $U$ in operator norm **restricted to those inputs** to error at most $\epsilon$.

* Real mode rotations, position shears and Fourier rotations.
* One-mode phases $\exp(i t\cos(\omega Q+\phi))$.

The parameters and the number of operations can depend on the target and the tolerance, independently of the physical block size.

**Proof.** Write $U=\exp(iK)$ by diagonalizing its finite-dimensional part and choosing a zero generator on the complement. The kernel $k(x,y)$ of $K$ is a finite sum of products of Schwartz functions. With
$$
 W(u,v) f(x)=e^{iu\cdot(x+v/2)} f(x+v),\qquad
 c(u,v)=\int_{\mathbb R^m} e^{-iu\cdot z} k(z-v/2,z+v/2)\,dz
$$
we have
$$
 K=(2\pi)^{-m}\int_{\mathbb R^{2m}} c(u,v)W(u,v)\,du\,dv .
$$
Indeed Fourier inversion at $z=x+v/2$ gives the kernel at $(x,x+v)$ and the integral over $v$ gives its action. The identity can first be tested on Schwartz functions, then extended by the integrability of $|c|$ and unitarity of $W$. Here $W(u,v)=\exp(i(u\cdot Q+v\cdot P))$.

The integral is strong on vectors. Cut off the integrable tails and use Riemann sums on compact sets. For example integrate $c$ over each cell and evaluate $W$ at a point in that cell. The norms of the sums are bounded by $(2\pi)^{-m}\|c\|_1$. The Weyl operators and their adjoints are strongly continuous, so taking increasingly large boxes and decreasing mesh gives strong convergence of both sums and adjoints. For any fixed vector, this follows by first fixing a compact region carrying all but an arbitrarily small $L^1$ tail. Symmetrizing gives self-adjoint sums $K_j$ of real multiples of
$$
             \cos(u\cdot Q+v\cdot P+\phi).
$$
Their uniform norm bound implies $e^{iK_j}\to e^{iK}$ strongly by polynomial approximation. On a fixed finite-dimensional input space this is uniform, by applying it to an orthonormal basis. We only need one sufficiently fine sum. The exponential of that finite sum is approximated in operator norm by a finite Lie product, since the summands are bounded.

Each linear form can be rotated to a single position times a scalar. A phase $\exp(i h Q^2/2)$ realizes $P\mapsto P+hQ$ and conjugating by the Fourier rotation gives all upper shears as well. Explicitly for $L(h)$ a lower shear and $R(h)$ an upper shear, $L(\tan(\theta/2))R(-\sin\theta)L(\tan(\theta/2))$ is the rotation of angle $\theta$ when the tangent is finite. Split any exceptional angle into two. First rotate each $(Q_i,P_i)$ to remove its momentum coefficient, then use real two-mode rotations to combine position coefficients. Inverse Fourier is the third power of Fourier up to phase. Conjugating the one-mode cosine phase therefore suffices, with a zero form giving just a scalar phase. This proves the lemma. Restricted operator norm controls trace distance of the corresponding outputs including any reference by applying the bound to a purification. $\square$

The packet states are smooth with compact support and the Fock wavefunctions are Hermite functions. Both are Schwartz. The proof requires no approximation uniform over the whole infinite-energy Hilbert space. The auxiliary cutoff below is taken in the **logical collective coordinates**, never on a physical-mode letter.

## 2. Initialization from noisy preparations

The logical gate lemma alone would not justify starting the circuit with a pure oscillator resource. We use two independently prepared blocks with gain $\sqrt n\,s$ as in [Section 4](channels.md). Their logical input $\rho_n$ obeys
$$
 \operatorname{Tr}\rho_n(N_1+N_2)\le B,\quad
 N_j=(Q_j^2+P_j^2-1)/2
$$
for a finite $B$ depending on the fixed noise, also allowing the neutral cycles before use. Here $N_j$ is a number operator for a *collective* pair. Extra neutral waiting for these inputs can be kept to $O(\log n)$ layers. Let $\Pi_M$ project onto the span of the $M^2$ two-mode products $|a,b\rangle$ with $0\le a,b<M$. Then $1-\operatorname{Tr}\Pi_M\rho_n\le B/M$. The normalized restriction differs in trace distance by at most $\sqrt{B/M}$, as follows by projecting a purification and computing its overlap. We use the projection only for the estimate.

On that finite subspace use the isometry
$$
               |a,b\rangle\longmapsto\phi_0\otimes |Ma+b\rangle.
$$
Complete it to a unitary on the sum of the source and target spaces by matching their orthogonal complements within the sum. Extend by identity elsewhere. This unitary is covered by the lemma. Discard the entire second block. On every state in $\Pi_M$ the ideal output of the first block is exactly $\phi_0$. The actual preparation error is bounded by
$$
 \sqrt{B/M}+\epsilon_{\rm compile}+\epsilon_{\rm physical}(n).
$$
First fix a sufficiently large $M$ and a sufficiently accurate finite synthesis. For that synthesis $\epsilon_{\rm physical}(n)\to0$ by the gate estimates, also on the unprojected input by its uniform moment bounds. In particular we do not postselect, assume a pure input at a noisy port or apply an isometry compressing the whole Hilbert space into a proper subspace. The larger moments on the discarded block for a more accurate synthesis are accommodated by the order of limits in Section 4.

## 3. Qubit gates, storage and readout

For any finite-arity qubit unitary use its action on the tensor products of the two logical packets and identity on the orthogonal complement. Compile using Section 1. This includes arbitrary one-qubit gates and an entangling two-qubit gate. We can restrict to a fixed universal set of targets. Successive Fourier, shear, mixing and nonlinear operations may move outside the packet subspace during synthesis. All corrections act directly on oscillator modes throughout. Syndrome cycles alone implement logical waits. The sign of the final position readout realizes computational basis measurement with vanishing error by [Section 5](channels.md). Other bases follow by gates. Unitary circuits with initialized ancillas and a final computational readout suffice for finite adaptive qubit circuits by coherent storage of the finite outcomes and controlled gates. Alternatively one can use finite classical branches.

The error criterion for quantum outputs allows the ideal decoder in [Section 2](channels.md). This is a subsystem criterion. After a final full cycle the relative state is known and independent, so comparison before decoding with the ideal logical output tensored with **that recovered relative state** gives the same vanishing-error guarantee. No physical postprocessing using an ideal decoder is needed for the classical output. Unknown quantum inputs, if present, start encoded and may have a reference. The encoding isometry is given in the channel construction. A computation from scratch needs only the noisy physical preparations above. No claim of arbitrarily accurate injection of an arbitrary unknown qubit through a single noisy unencoded port is used.

## 4. Quantifiers and syndrome disposal

The conclusion holds for every fixed finite variance $\nu\ge0$ in the one-quadrature memory and gate model. The value one was an arbitrary normalization. No finite threshold is identified. Difference-mode syndrome outcomes are discarded. The separate homodyne outcomes for implementing logical gates still drive feedforward. This leaves noise in both quadratures during waits and gates unresolved.

In each round the replacement covariance entries and retained kick variance are affine functions of $\nu$. The site bound sums a geometric series against these finite coefficients. The neutral-cycle noise scales as $5\ell\nu/(ns^2)$ and still tends to zero. For the fixed-frequency implementation, calibration divides by a Gaussian characteristic function at a fixed frequency. This factor is strictly positive for every finite variance. Constants, the initial energy cutoff, the synthesis cost and the requisite block size can all depend on the fixed variance. There is no uniform claim as the variance grows with the block size.

Fix $\nu\in[0,\infty)$, any finite qubit circuit and any target trace distance $\delta>0$. Choose the finitely many cutoffs and synthesis precisions so that their summed preparation-tail and ideal compilation errors are below $\delta/2$. The remaining program is a finite list of oscillator primitives with fixed logical parameters.

One can first replace all implemented primitives by their ideal forms acting on the same mixed starting blocks. At each boundary discard or reset relative modes as prescribed. The full neutral cycles make the collective channels autonomous, including when a preceding gate entangled the relative and collective variables. The [moment and gate estimates](gates.md) on this fixed program bound the sum of the physical errors by $o(1)$ as $n\to\infty$ through powers of two. To see the error summation, compare the two channels at a step on the actual noisy prefix state and use contraction for the subsequent ideal steps. Those prefix moments are bounded uniformly, including for all encoded input-reference states. Preparation of the momentum resources and the amplified readout are already included in the Fourier channel estimate. At the second comparison, replace the ideal compiled oscillator operations by their intended qubit operations one at a time on the ideal qubit prefixes. They lie in the finite spaces used by the compiler. For preparation use the bound of Section 2. This gives a total trace distance at most $\delta$ for all sufficiently large $n$, including after readout by contraction. The argument is uniform in the reference, equivalently in half the diamond norm on the finite input code.

For the same sufficiently large $n$, the physical mean energy per mode at every layer is bounded by a constant at fixed variance by [Section 3 of the gate proof](gates.md), including temporary resources and waiting modes. It is the unconditional mean over the prescribed noisy channels and measurements. Neither a hard photon cutoff nor a bound on every Gaussian measurement branch is asserted.

For a scaling sequence take $\delta_j=2^{-j}$, fix a compiler choice at each $j$ and choose strictly increasing dyadic cutoffs $n_j$ beyond which both its accuracy and the same energy ceiling hold. Use the $j$th synthesis on $n_j\le n<n_{j+1}$. This gives a family whose logical error tends to zero by scaling the number of modes. The same diagonal selection can cover all circuits of length and width at most $j$ over a fixed finite universal alphabet at step $j$, since there are finitely many such circuits. The proof gives no critical variance. The construction is an existence theorem without an efficient overhead claim. In particular a fixed nonzero variance in the other memory quadrature would add variance $ns^2$ times that variance to $P$ even at one wait. That channel and photon loss require other ideas.
