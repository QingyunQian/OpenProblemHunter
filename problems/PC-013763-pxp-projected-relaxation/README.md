# PC-13763 | Linear persistence after global spectral projection in PXP

**Result.** Take a fixed local insertion and fixed $z=e^{2ik}$ along rings with $z^N=1$, $N=L/2$. For every nonzero normalized defect sum $\Xi$, and any normalized spectral projection $\Psi=R\Xi/\sqrt w$ with $`[R,H]=0`$, $`w=\|R\Xi\|^2\ge w_0>0`$, we exhibit a fixed finite-block measurement that stays separated from the constrained infinite-temperature value for $`|t|\le c(w_0)L`$. The conclusion holds at each translate of the block, even for a projection that breaks cell translation symmetry. The projected mean energy and width are bounded. For deletion of the **entire zero space alone**, the weight condition follows automatically whenever the projected state persists. We give a corresponding criterion for other deleted scars.

We also obtain a spectral alternative with a test at resolution $`O(1/L)`$. If a fixed energy carries macroscopic weight, the vector selected in its eigenspace is nonthermal. In the absence of atypical diagonal weight, an order-one coherent signal in that narrow frequency band is necessary. Which branch actually occurs for general PXP defects remains open.

This addresses the projection gap highlighted by [Challenge #2970](https://github.com/OpenRSI-Foundation/physics-commons/issues/2970). The starting points are [Lin, Chandran and Motrunich, Appendix F](https://arxiv.org/pdf/1910.07669) and the finite-size defect analysis in [arXiv:2503.16327, §VIII](https://arxiv.org/pdf/2503.16327).

## A local test uniform in the normalization

Use $A^s=B^s/\sqrt3$ and let $`P_I`$ project onto the open MPS span on a consecutive interval $I$ of cells, obtained by allowing both virtual boundary indices to vary. Put $`Q_I=1-P_I`$. The transfer map $`\mathcal E(X)=\sum_s A^s X A^{s\dagger}`$ is unital and trace preserving. On the identity, diagonal traceless, symmetric off-diagonal and antisymmetric off-diagonal matrices its eigenvalues are respectively $1,1/3,-1/3,1/3$. Thus for $`|I|,N-|I|`$ sufficiently large the reduced seed state satisfies

$$
 \rho_I^\Phi\ge b P_I,\qquad b>0
$$

uniformly. Indeed the Gram matrix of the four open vectors is the reshuffling of $`\mathcal E^{|I|}`$ and converges to $`I_4/2`$. The complementary Gram matrix with boundary indices reversed does too. Contracting them for the ring and normalizing gives four eigenvalues converging to $1/4$. This calculation also makes the test explicit.

If two disjoint intervals have gaps larger than the cell diameter $s$ of the insertion on both sides, $`Q_I Q_J\Xi=0`$. Each term in the sum is untouched on at least one interval, where the seed belongs to the open span. Pack $`m=\lfloor N/(|I|+s+1)\rfloor`$ such translates. Their commuting failure tests can have at most one simultaneous failure on $\Xi$. By cell momentum,

$$
 \langle Q_I\rangle_\Xi\le 1/m.
$$

No triangle inequality over translated defects, or lower bound on the original unnormalized sum, is needed here.

Fix a block $B$ of $\ell$ cells. Extend PXP to the whole spin tensor product using its displayed local terms. By finite-range [Lieb–Robinson locality](https://arxiv.org/abs/0712.3318), $`Q_B(t)`$ has an approximant $`O_I`$ on the enlargement of $B$ by $r$ cells on each side, with operator error $`\eta\le C_\ell e^{-\mu(r-v|t|)}`$. Since $`Q_B(t)\Phi=0`$,

$$
 b\|O_I P_I\|^2\le {\rm Tr}(\rho_I^\Phi O_I^\dagger O_I)\le\eta^2 .
$$

Consequently $`\|Q_B(t)P_I\|\le(1+b^{-1/2})\eta`$. Use $`r=\lceil v|t|+3\mu^{-1}\log N\rceil`$ and the packing bound to obtain

$$
 \|Q_B\Xi(t)\|\le m^{-1/2}+(1+b^{-1/2})\eta=:\delta_L(t).
$$

For any desired small constant this is below it uniformly for $`|t|\le cL`$, choosing $`c>0`$ small and then $L$ large.

## The global projection

The conserved overlap is $\sqrt w$. Splitting it on the two block outcomes gives

$$
 \sqrt w\le\|P_B\Psi(t)\|+\delta_L(t),\qquad
 \langle P_B\rangle_{\Psi(t)}\ge(\sqrt w-\delta_L(t))_+^2 .
$$

This even holds for each translate of the block since the bound on $\Xi$ holds at every translate. No locality of $R$ was used. In particular the conclusion applies block by block even when the projected vector loses cell momentum.

The constrained infinite-temperature marginal is diagonal. Its largest word probability is at most $C\varphi^{-2\ell}$, $`\varphi=(1+\sqrt5)/2`$, by counting legal completions using Fibonacci numbers. The rank of $`P_B`$ is at most four, hence its thermal probability is at most $4C\varphi^{-2\ell}$. Matrix elements may equivalently be measured after compression to the constrained space. Energy density zero is the infinite-temperature density because $H$ is off-diagonal. Choose $\ell$ fixed so the thermal value is below $`w_0/16`$, then choose $c$ with $`\delta_L\le\sqrt{w_0}/4`$. This proves persistence at probability at least $`9w_0/16`$. The same proof takes $w=1$ for the original sum.

## Energy bounds and the retained weight

Here are details handling possible cancellations of the momentum sum. We use the left gauge of [uniform MPS tangent vectors](https://arxiv.org/abs/1810.07006). For a fixed tensor $W$ replacing $p$ consecutive cells, denote by $`S(W)`$ the ring sum of insertions with weights $z^m$, using the unnormalized trace seed built from $A$. For a centered sum, either it vanishes identically on all sufficiently large compatible rings or

$$
 \|S(W)\|^2/N\longrightarrow c_W>0.
$$

To verify this, decompose $`W^{s_1\ldots s_p}=W_\perp^{s_1\ldots s_p}+A^{s_1}Y^{s_2\ldots s_p}`$ by contracting on the left with $`A^{s_1\dagger}`$ and summing. The second sum is $`z^{-1}S(Y)`$ with a shorter replacement. Repeat down to one cell. At one cell subtract a scalar multiple of $A$ to make the left contraction traceless. Add $A^s X-z^{-1}X A^s$, whose momentum sum telescopes exactly. The left contraction changes by $`(1-z^{-1}\mathcal E^*)X`$, invertible on traceless matrices. Thus all terms except the scalar are left-null. Extend shorter terms on the right by ordinary tensors and combine to one left-null tensor $U$. The scalar sum vanishes for $z\ne1$. For $z=1$ its coefficient is zero by centering, since the overlap per translate of $U$ with the seed tends exponentially to zero.

Equal-position contractions converge to $`\tfrac12\sum_{\mathbf s}{\rm tr}(U^{\mathbf s\dagger}U^{\mathbf s})`$. For different positions there is an untouched arc of at least $`(N-2p)/2`$ cells. Replacing its transfer power by the stationary map gives zero because the earliest replacement after that arc contracts with an ordinary first tensor on the other layer. This works for overlapping replacements too. The error is $`O_p(3^{-(N-2p)/2})`$ with a constant depending on the fixed tensor. Even after summation it is negligible. If $U=0$ the identities were exact, proving the dichotomy.

For any fixed polynomial $f$, $`f(H)S(D)`$ is another fixed-block sum, replacing $D$ by $`f({\rm ad}_H)D`$ because $H\Phi=0$. The fixed nested commutators have bounded support and the sum remains centered. Hence all fixed moments $`\langle H^{2j}\rangle_\Xi`$ are bounded. In particular $`\langle H^2\rangle_\Psi\le \langle H^2\rangle_\Xi/w`$, controlling both mean and variance.

Suppose the deleted subspace lies in a fixed finite set of energies $F$, and put $`f(x)=\prod_{e\in F}(x-e)`$. If $`f(H)\Xi`$ is nonzero along arbitrarily large compatible rings then its squared norm is bounded below eventually, by the dichotomy applied to numerator and denominator. Since $`Rf(H)=f(H)`$,

$$
 w\ \ge\ \frac{\langle f(H)^2\rangle_\Xi^2}{\langle f(H)^4\rangle_\Xi}\ \ge c_F>0 .
$$

For deletion of complete energy spaces the remaining case gives zero projected vector, in particular for $F=\{0\}$. For partial removal inside degenerate spaces with all support in $F$, the energy bound is automatic but the overlap condition for our persistence proof must still be checked. If the additional deleted energies vary with size, the original weight-conditioned theorem still applies.

## A spectral diagnostic that respects degeneracy

Use $\chi=\Xi$ or $\Psi$ and write $`p_E=\|\Pi_E\chi\|^2`$, $`u_E=\Pi_E\chi/\sqrt{p_E}`$ for positive masses. These are exact eigenvectors specified without an arbitrary basis choice. If $`p_E\ge a>0`$, the overlap of $`u_E`$ with $\Xi$ is at least $`\sqrt{a w_0}`$ (take $`w_0=1`$ for $`\Xi`$). The preceding block proof at time zero, with a sufficiently long fixed block, then witnesses a nonthermal eigenvector of nonvanishing weight. The energy bound keeps such $E$ in a bounded window.

More generally let $`P=P_B`$, $\theta$ its constrained thermal expectation and use the nonnegative normalized time kernel

$$
 K_T(t)=\frac{1}{2\pi T}\left(\frac{\sin(t/(2T))}{t/(2T)}\right)^2 .
$$

Its transform is $`(1-T|\omega|)_+`$. Take $T=\alpha L$ with $\alpha$ small enough that the mass on $`|t|\le cL`$ exceeds $3/4$. The integral of $`\langle P\rangle_{\chi(t)}-\theta`$ is then at least $`w_0/4`$ for large rings. It equals

$$
 \sum_E p_E(\langle u_E|P|u_E\rangle-\theta)
 +\sum_{E\ne E'}\sqrt{p_Ep_{E'}}(1-T|E-E'|)_+
 \langle u_E|P|u_{E'}\rangle .
$$

Both sums can be restricted to a sufficiently large **fixed** window around the mean with arbitrarily small total error. Indeed the omitted norm is $`O(1/W)`$ for half-width $W$ by the second moment, uniformly in time, and the diagonal tail is $`O(1/W^2)`$.

Thus a nonvanishing positive diagonal excess implies nonvanishing weight of atypical eigenvectors by boundedness. If atypical weight vanishes, the coherent second sum must stay positive and of order one despite its shrinking band. For comparison, independent uniform random phases on the distinct energy components give zero mean for this sum and variance at most $`\max_E p_E`$ by $`\sum_{E'}|\langle u_E|P|u_{E'}\rangle|^2\le1`$. In the no-atypical-weight scenario the maximum tends to zero by the preceding single-energy test. This supplies a phase-sensitive distinction from the randomized state with identical energy populations. The lower bound alone cannot decide the limiting diagonal excess of the actual PXP sequence.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
