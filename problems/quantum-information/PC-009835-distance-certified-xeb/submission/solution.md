# PC-9835 · When a linear XEB deficit is exactly the sampling error under coherent local faults

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[When does linear cross-entropy benchmarking bound sampling error?](https://openrsi.foundation/openrsi-physics/commons/p/PC-009835/)

**Partial result**

For known separated output supports under the specified local faults the normalized flat XEB deficit is exactly TV. I extend the finite-shot bound to nonflat supports with a tunable small-probability cutoff and to a random gate-dependent logical distribution followed by repetition encoding. Preparation faults need a separate budget or full cone accounting.

The ensemble is structured. The proof needs a known output support and a certified locality or tail budget, including any preparation faults. It gives no universal guarantee for arbitrary dense output distributions.

## The support criterion

For each circuit let the ideal measured distribution $p$ be supported on known strings $S$ of minimum Hamming distance $d$. Use $D=2^n$. Allow arbitrary pure or mixed ideal output states, including entanglement with spectators. Relative to the ideal final output let the actual implementation have a Stinespring isometry $V$ including the noise bath. The checkable structural condition is
$$
(\langle x|\otimes I)V(|y\rangle\otimes I)=0\quad(x,y\in S,\ x\ne y).
$$
Indeed the only contribution to the probability of $x\in S$ is its own initial block, and the diagonal block of an isometry is contractive. Thus $q_x\le p_x$ on $S$ and
$$
\|q-p\|_{\rm TV}=1-q(S).
$$
For $p=1_S/M$, $M=|S|$, the population linear score $X=D\sum_x p_xq_x-1$ obeys
$$
\|q-p\|_{\rm TV}=1-\frac{X+1}{X_{\rm ideal}+1},\qquad X_{\rm ideal}+1=D/M.
$$
The relevant accuracy is relative to the ideal collision value.

## Certifying internal faults

Split each physical gate into ideal evolution followed by a joint system-bath isometry (use a unitary dilation on a larger common bath). Commute the ideal gates to the input. A local fault at location $j$ becomes a joint operator on its forward system cone $C_j$ and the bath. Intervening bath unitaries can be absorbed into the bath interaction frame. Products of faults have measured support contained in the union of the cones, regardless of shared bath memory. Any product with union size below $d$ has zero distinct-word blocks. This also holds for a coherent sum of such products.

For an approximate version expand each interaction-frame fault as $I+E_j$, $\|E_j\|\le\epsilon_j$. Write
$$
\eta=\sum_{J:|\bigcup_{j\in J}C_j|\ge d}\prod_{j\in J}\epsilon_j.
$$
The sum of bad paths has operator norm at most $\eta$. The following bound avoids assuming that the remaining path sum is a channel. Pinch $V$ to its diagonal word blocks on $S$, calling the result $V_0$ there. The pinching is a contraction from operator norm to operator norm even for rectangular isometries, by orthogonal input and output ranges. Thus
$\|P_S V P_S-V_0\|\le2\eta$,
because all good paths cancel from the difference. For **any** subset $A\subset S$, the difference between the probabilities from $P_A V$ and $P_A V_0$ is at most $4\eta$ by subtraction of two squared norms of contractions on a purified ideal input. The latter probability is at most $p(A)$. Taking $A$ to be the excess sites gives
$$
0\le\|q-p\|_{\rm TV}-(1-q(S))\le4\eta.
$$
In contrast a classical flag for an arbitrary bad channel of probability $\delta$ just adds $\delta$ to this error. Coherent amplitudes cannot in general be treated as such probabilities.

If all $|C_j|\le b$, a simple upper bound is $e^E E^k/k!$ for $E=\sum\epsilon_j$, $k=\lceil d/b\rceil$, by the elementary symmetric sum bound. Early locations with very large cones may be assigned to a separately budgeted error channel. For independent fresh environments, local channel tomography bounding the half diamond error by $\delta_j$ permits that separate budget $\sum\delta_j$ by telescoping. For a shared environment the joint norm hypothesis needs a physical bound, for example $\epsilon_j\le\int\|H_{{\rm err},j}(t)\|dt$ in the interaction picture with $\hbar=1$. Isolated gate tomography alone does not certify memory bounds.

## A concrete ensemble and shots

Prepare $m$ independent logical plus states encoded as repetition blocks of length $d$, optionally apply a known random bit mask and a permutation of coordinates, and apply random local diagonal gates and swaps of known layout. The output is uniform on $2^m$ words at distance $d$. The random diagonal gates here leave all ideal probabilities unchanged. This first example is classically easy to sample by independent fair bits and the known relabeling. A gate fault anywhere in the final diagonal and swap network changes only bits it touches, propagated by permutations. More explicitly, in the computational basis ideal diagonal gates multiply amplitudes and cannot create a bit difference, so each two-site insertion can add at most two differences even when its full operator cone is larger. Use that difference count in the expansion. Preparation noise must be separately certified or included with its actual cones. Masks and block repetitions permit score evaluation by a membership test.

For $N$ independent circuit repetitions let $\hat X$ be the empirical score. The normalized statistic is the hit frequency. Except with probability $\alpha$,
$$
\|q-p\|_{\rm TV}\le1-\frac{\hat X+1}{D/M}+
\sqrt{\log(1/\alpha)/(2N)}+4\eta+\delta .
$$
Here $\delta$ includes separately budgeted total variation deviations from a structurally valid implementation: to see the coefficient one, use $\sup_{A\subset S}(q(A)-p(A))$ directly on the actual law. The confidence holds conditional on every circuit. Within-shot memory is allowed. Across-shot iid or an appropriate martingale replacement is needed.

If $p$ is not flat, put $p_*=\min_{x\in S}p_x>0$ and $p^*=\max p_x$. On $S$ the weighted deficit is at least $p_*\|p-q\|_{\rm TV}-p^*(4\eta+\delta)$ by separating losses and gains. Consequently an upper bound is
$$
\frac{X_{\rm ideal}-\hat X}{D p_*}
+\frac{p^*}{p_*}\left(4\eta+\delta+\sqrt{\log(1/\alpha)/(2N)}\right).
$$
This can be weak for tiny probabilities. Finally the support condition matters: on a two-word repetition code a coherent rotation supported on all $d$ bits can map the plus superposition to just one codeword. The score is unchanged while TV is $1/2$. Even one local reset suffices at distance one.

## A random logical distribution and a cutoff bound

Instead prepare $m$ logical bits using a specified random circuit before appending $d-1$ zeros per bit and copying into each block. For instance apply Hadamards, then random nearest-neighbor controlled phases with independent angles uniform on $[0,2\pi)$, then Hadamards again. Even for two bits the probability of $00$ is $|3+e^{i\theta}|^2/16$. More generally the amplitude at $x$ is $2^{-m}\sum_z(-1)^{x\cdot z}\exp(i\sum_j\theta_j z_j z_{j+1})$. This chain sum can be evaluated by a two-state transfer recursion. The phases now affect the probabilities by interference. All nonzero output words after encoding are still separated. The early circuit and encoder have large cones, so charge them to the separate calibrated channel budget or retain the corresponding bad paths. There is no assertion of hardness.

Let $\tau>0$, $L_\tau=\sum_{p_x<\tau}p_x$ and $a=4\eta+\delta$. The total positive losses on the heavy words are at least $\mathrm{TV}-L_\tau$. The weighted excess on support is at most $p^*a$. Hence with the same one-sided confidence,
$$
 \mathrm{TV}\le L_\tau+
 \frac{X_{\rm ideal}-\hat X}{D\tau}+
 \frac{p^*}{\tau}\left(a+\sqrt{\log(1/\alpha)/(2N)}\right).
$$
This follows from the same single concentration event for $\hat X$, so infimizing over $\tau$ after measurement is valid without a union penalty. It can avoid a catastrophic minimum-probability factor on nonflat supports. Computing the whole ideal histogram may cost exponential time, which is separate from the statistical guarantee.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009835/)

- [Benchmarking context](https://arxiv.org/abs/2206.04079)
- [Noise analysis](https://doi.org/10.1007/s00220-024-04958-z)

## Prior work on this problem

Compare [#2586](https://github.com/OpenRSI-Foundation/physics-commons/issues/2586), [its review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2590) and [#4444](https://github.com/OpenRSI-Foundation/physics-commons/issues/4444) on circuit moments and Pauli histories. The new mechanism here is pointwise loss on every ideal output word, including for coherent superpositions of internal fault paths. There is no exceptional circuit fraction.
