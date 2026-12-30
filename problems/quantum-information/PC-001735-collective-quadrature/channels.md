# Collective coordinates, noisy syndrome extraction and bounded-energy gain

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This note fixes the model and proves the Gaussian circuit estimates for [PC-1735](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1735). See [gates](gates.md) for the nonlinear operation, [compilation](compile.md) for the finite-circuit theorem, and the [overview](README.md) for the scope.

## 1. Noise, operations and target

Use $[q,p]=i$, with vacuum variances $1/2$. A displacement by $x$ in $q$ is $\exp(-ixp)$. The mean photon number of a mode is $(\langle q^2+p^2\rangle-1)/2$. Bounds on moments are for the actual states averaged over the physical noise and measurement outcomes, including feedforward.

Fix a known parameter $0\le\nu<\infty$. All constants below may depend on this fixed variance. Take the following independent noise at every elementary layer, including during preparation of other blocks.

* Each surviving output mode of an ideal one-mode or two-mode gate, including a wait, undergoes a centered Gaussian displacement in $q$ of variance $\nu$. The two outputs of a pair have independent kicks.
* Each fresh physical preparation is a vacuum followed by independent centered Gaussian displacements in **both** quadratures of variance $\nu$ each.
* Destructive homodyne in $q$ or $p$ is preceded by a fresh $q$ kick of variance $\nu$ and the number reported has independent centered Gaussian readout noise of variance $\nu$. No incoming mode is reused after a destructive measurement.
* Classical calculation, clocks and feedforward parameters are ideal. Arbitrary disjoint pairs can be coupled in parallel. Idle modes are charged throughout the protocol. We use no quantum communication through a noiseless channel.

The gate set is real orthogonal mode mixing (the same matrix on both quadratures), single-mode reciprocal squeezing with gains in $[2^{-1/4},2^{1/4}]$, displacements, quadratic phases in position including a two-mode position coupling, and one-mode phases $\exp(i u\cos(vq+\phi))$ with real calibrated parameters. These are one- and two-mode primitives with the stated noise model. The nonlinear potential can have a frequency that depends on block size. We make no assumption of a finite analog control alphabet, passive optics alone or geometric locality.

In particular the memory and gate channel has **only one displacement quadrature**. Independent nonzero diffusion of both quadratures during storage or gates, generic local faults, and photon loss are outside the theorem. The allowance of a specified local oscillator model in the problem matters here. None of the noise strengths in the stated model are sent to zero as the block grows.

## 2. Code and decoder

Let $n=2^l$ be the number of physical modes per block and take
$$
 s=(1+\log n)^{-1/4},\qquad
 Q=\frac1{ns}\sum_i q_i,\qquad P=s\sum_i p_i .
 \tag{1}
$$
Here and below $\log$ is natural unless a base is shown. The unit-normalized sum mode has quadratures $q_0=\sqrt n\,sQ$, $p_0=P/(\sqrt n\,s)$. In particular $[Q,P]=i$. Use the other real Walsh modes as relative modes. Concretely the physical labels are $i\in\mathbb F_2^l$ and the row of the orthogonal matrix for $a$ has entries $(-1)^{a\cdot i}/\sqrt n$. Label $0$ denotes the sum mode when referring to these transformed coordinates.

Choose two fixed smooth normalized logical wavefunctions of $Q$ supported respectively in $[-3,-1]$ and $[1,3]$. One example is the normalized function $\exp(-1/(1-x^2))$ on $(-1,1)$, zero elsewhere, translated to centers $-2,+2$. This is a two-dimensional subspace of the single joint canonical pair (1). The encoding isometry puts a qubit in this subspace and takes independent vacuum relative modes. Equivalently its wavefunction is the wavefunction of the input in $q_0/(\sqrt n\,s)$, times $(\sqrt n\,s)^{-1/2}$ and the product of relative vacuum factors. These coordinates define the code mathematically. The circuits never assemble the high-variance sum coordinate in one physical mode.

Decoding for the error criterion discards relative modes and uses the inverse of the logical isometry on the two-dimensional subspace. Map leakage to a fixed state to give a channel. Any state of the relative modes may be used when judging logical information. The syndrome gadget below actively restores them to an input-independent noisy state. For a physical computational-basis measurement we instead use the destructive readout in Section 5.

With bounded logical second moments the encoded contribution to $\langle q_i^2\rangle$ is $s^2\langle Q^2\rangle$ and that to $\langle p_i^2\rangle$ is $\langle P^2\rangle/(n^2s^2)$. Both are uniformly bounded, and each relative contribution is at most $1/2$ on the encoded input. The entire logical suppression mechanism acts on a continuous pair. For example independent $q$ kicks at one wait give a displacement of $Q$ with variance $\nu/(ns^2)$ and leave $P$ unchanged.

## 3. Syndrome circuit

In a round along direction $j$ of the binary cube, pair the modes at $i$ and $i+e_j$. Use a common scalar gain $g>0$ with $2^{-1/4}\le g\le 2^{1/4}$.

1. Apply $(q,p)\mapsto(g q,p/g)$ to every mode.
2. Apply a real balanced beam splitter to each pair, giving the normalized sum and difference.
3. Homodyne the difference in $q$ and discard it. The sum waits.
4. Prepare a fresh vacuum in place of the difference. The sum waits.
5. Undo each beam splitter.

Every layer is noisy as in Section 1. The difference measurement gives a continuous syndrome for that pair. We need no estimate of the sum displacement from that syndrome. Replacing the measured difference removes the relative error completely up to the fresh noise. This is a nonselective recovery and every outcome is accepted.

In Walsh coordinates the round acts exactly as follows on the averaged state. For $a_j=0$ it applies $(q_a,p_a)\mapsto(gq_a+\eta_a,p_a/g)$ with $\eta_a$ independent centered Gaussian of variance $5\nu$. For $a_j=1$ it replaces the mode with an independent centered Gaussian of variances $1/2+2\nu$ in $q$ and $1/2+\nu$ in $p$. The five retained kicks come from the first layer, the two beam-splitter layers and both waits. For the reset difference only preparation and the last layer remain. To verify the mode description, the pair sums and differences span the two eigenspaces of translation by $e_j$. The mapping inside either eigenspace is orthogonal. Independent equal-variance Gaussian vectors within a subspace stay independent under these changes of basis, and the product of identical centered reset states is invariant there. Discarding the measurement result implements a partial trace on each removed mode even if it is entangled with the rest. Thus the description also holds on arbitrary inputs entangled with a reference.

Cycle through all $l$ directions, repeating cyclically as needed. A full cycle restores every relative mode and factors it from the logical pair and any reference. At gain one the only change to the logical system is an independent $Q$ kick with variance $5l\nu/(ns^2)$. Between gadgets we can take additional rounds with $g=1$ so any required wait of order $\log n$ layers has the same order of accumulated logical noise. Rounds on waiting blocks can run in parallel with local gates on other blocks, padding a constant number of elementary waits for synchronization. In particular a wait of order $\log n$ never requires leaving all relative modes untouched for order $\log n$ layers.

### Energy of the relative modes

After a full cycle, or earlier starting from independent noisy vacua, consider the number $j$ of consecutive most recent rounds since the last reset of a nonzero Walsh coordinate, capped at the number of rounds so far. Among all $n$ labels the fraction of nonzero labels surviving at least $j$ consecutive rounds without reset is at most $2^{-j}$ for $0\le j<l$, and zero for $j\ge l$. In either quadrature the variance after $j$ retained rounds is at most
$$
 C_0\sum_{t=0}^j 2^{t/2}
$$
for $C_0=C_0(\nu)$ finite at every fixed variance, since both gain squares are at most $\sqrt2$. Hence the mean over the nonzero coordinates, normalized by $n$, is at most $C_0\sum_{t\ge0}2^{-t/2}$. This is the contribution at each physical site since every squared Walsh entry is $1/n$. The single sum coordinate is estimated separately below. At unit gain the largest relative variance after one full cycle is $O(1+l)$ and the mean is $O(1)$.

The same unit-gain reset can be applied immediately after an operation that perturbs or correlates the relative modes. If every physical input quadrature has second moment at most $B$, the retained input contribution at each site after a partial unit-gain cycle is a group average of the corresponding input quadrature over a subcube. Its root mean square is at most $\sqrt B$ by the triangle inequality. Indeed the retained Walsh projection is a product of the commuting pair-averaging matrices $(I+\mathrm{shift}_{e_j})/2$. The independent noise and resets add bounded second moments by the preceding geometric sum. Thus no intermediate partial cycle requires independence of its input modes. The two-mode primitives within a round have bounded coefficients and only a constant number of layers, so the same uniform boundedness holds between those layers. We start any long gain procedure with fresh product vacua or a full neutral cycle.

## 4. Momentum resources and preparation of bounded-energy logical inputs

Write $a=2^{1/4}$. Starting with $n$ independent noisy vacua apply gain rounds with $g=a$ until the desired total gain $G\ge1$ is reached, using a final factor in $[1,a]$ to get the exact value. The number of rounds is $O(\log n)$ for the two choices below. The sum coordinate remains centered with
$$
 \operatorname{Var} q_0=O(G^2),\qquad
 \operatorname{Var} p_0=(1/2+\nu)/G^2 .
$$
For the first bound divide by the cumulative gain at every step. The rescaled injected variances have a convergent geometric sum, allowing the final fractional step. The same estimates hold at every intermediate gain.

* With $G=\sqrt n$ this is a momentum resource. Its logical $P$ variance is $(1/2+\nu)s^2$ and its logical $Q$ variance is $O(1/s^2)$. This resource will be consumed in the Fourier gate. Its physical second moments are bounded by Section 3 and $G^2/n\le1$.
* With $G=\sqrt n\,s$ both logical second moments are bounded by a constant at fixed variance. For large $n$ this gain exceeds one. We use two independent such blocks in [the initialization procedure](compile.md). They may be mixed. Merely undoing the nominal scaling would not give a pure logical vacuum with vanishing trace error.

## 5. Destructive readout

For $Q$ homodyne measure all $q_i$ and return their sum divided by $ns$. The additional variance is $2\nu/(ns^2)$, including premeasurement kicks. For a logical bit in the two wavefunctions in Section 2, report the sign of this measurement. The ideal measurement is exactly computational-basis readout after coarse graining. The unit gap from zero bounds the extra error probability by $2\nu/(ns^2)$ using Chebyshev. The same bound applies to the measurement with an external reference because the two supports are disjoint and the measurement is diagonal in position.

For $P$ homodyne first perform a neutral cycle, then use reciprocal gain rounds $g=1/a$ and a possible fractional last step to amplify the sum momentum by $G=\sqrt n$. Every retained sum momentum is transformed deterministically. The $q$ kicks, including those before destructive readout, leave momentum unchanged. Measure the $n$ momenta with independent readout noise and return
$$
                       \frac{s}{G}\sum_i m_i .
$$
This is the exact logical $P$ measurement followed by independent Gaussian noise of variance $\nu n s^2/G^2=\nu s^2$. Coarse graining the commuting homodynes by their sum gives the sum-coordinate spectral measure, even when there is entanglement with other modes. Since the measured block is discarded, its action on every external system depends only on the POVM. During this readout the sum momentum contribution per physical site is at most $\langle P^2\rangle/(n s^2)$. The sum position contribution contracts up to bounded extra noise. This covers the case $\langle P^2\rangle=O(1/s^2)$ after a coupling to a momentum resource. The relative energy estimates apply throughout.
