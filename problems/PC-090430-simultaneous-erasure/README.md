# Simultaneous identification for flagged random subsets of quantum registers

For [PC-90430](https://github.com/OpenRSI-Foundation/physics-commons/issues/3524), take an input of finitely many registers of dimensions $`d_i`$. Independently of the input choose a subset $S$ by an arbitrary fixed distribution, output its quantum registers intact together with the subset flag, and discard all others. The simultaneous ID capacity and ordinary transmission capacity are both

$$
\sum_i\Pr(i\in S)\log_2 d_i,
$$

with a strong converse for simultaneous identification. This includes the quantum erasure channel with capacity $`(1-p)\log_2 d`$ in this task. For any finite mixture of channels factoring through systems of dimensions $`b_s`$ we rederive the upper bound $`\sum_s p_s\log_2 b_s`$, with or without output flags. In particular for the unflagged depolarizer $`(1-p)\rho+pI/d`$ the bound is $`(1-p)\log_2 d`$ for arbitrary joint decoders. It improves the bare dimension bound but need not be sharp.

## Priority and comparison with Singh

The mixture converse and the flagged-register equality already follow from Singh's results combined with the standard coding lower bound. The contribution offered here is a direct, two-stage matrix-sampling proof of an effect-packing estimate, and its application to this family. It gives a common finite alphabet followed by short test-specific empirical averages. It does not improve the earlier one-shot estimate.

To see the overlap, write $`A_y`$ for the pulled-back submeasurement after discarding atypical branches. Complete it with $`A_\perp=I-\sum_y A_y`$ and never accept on $\perp$. For the resulting classical-output channel $\mathcal M$ the unnormalized Choi matrix has blocks $`A_y^T,A_\perp^T`$. For $V$ diagonal with their respective operator norms on its diagonal,

$$
J_{\mathcal M}\le I\otimes V,\qquad 2^{I_{\max}(\mathcal M)}\le\mathrm{Tr}(V)=L+\|A_\perp\|_\infty\le L+1.
$$

This is a feasible point of Singh's Eq. (3.2). Dephasing the output of any feasible point shows equality at the middle cost. In the independent branch truncation here $`A_\perp`$ is the discarded probability times the identity.

The original simultaneous code is now an ordinary ID code on **one use** of this completed block channel of input dimension $D$. The discarded mass increases the first error by at most that amount and cannot increase false acceptance. For any fixed positive $\zeta$ strictly below the residual gap, Theorem 2.10 of arXiv:2608.11000v1 with block count one and Lemma 3.2 give

$$
\log_2 M \le O(\zeta^{-2}\log(2D))\,\mu^*(\mathcal M)
\le O(\zeta^{-2}\log(2D))(L+1).
$$

Here $`\mu^*`$ is the optimized Euclidean quantity in Singh's earlier Gaussian converse (arXiv:2606.05032v1, Theorem 5.2). The one-use form matters because the common POVM can change with blocklength. For a sequence with error sum bounded away from one, $\zeta$ can be held fixed for large $n$. The typical branch cost below is $`L\le2^{n(\sum p_s\log_2 b_s+\delta)}`$ and $\log D$ grows at most linearly. Taking the second logarithm, dividing by $n$ and sending $\delta$ to zero proves the same strong converse. The matching classical code below gives the flagged equality. The same argument applies along a subsequence with a fixed error gap.

- [Singh, arXiv:2608.11000v1](https://arxiv.org/abs/2608.11000v1), Theorem 2.10, Eq. (3.2) and Lemma 3.2
- [Singh, arXiv:2606.05032v1](https://arxiv.org/abs/2606.05032v1), Theorem 5.2

## Compressing the common measurement

Consider positive input effects $`A_y`$ on a $`D`$-dimensional space with $`\sum A_y\preceq I`$, possibly after discarding a submeasurement. Put $`L=\sum_y\|A_y\|_\infty`$. Suppose $M$ postprocessed tests have pairwise operator distances at least $`\Delta>0`$. Then

$$
\log_2 M\le O\left(\frac{L\log(2D)}{\Delta^2}\log(2D/\Delta)\right). \tag{1}
$$

Crucially, the outcome count is absent. Discard zeros. Write each test as $L$ times the expectation of an atom sampled by drawing $y$ with probability $`\|A_y\|_\infty/L`$ and retaining $`A_y/\|A_y\|_\infty`$ with the test's acceptance probability, otherwise using zero. The scaled summand $X$ satisfies $0\le X\le LI$, $\mathbb E X\le I$, $\mathbb E X^2\le LI$. Thus the centered norm is at most $L$ and centered second moment at most $LI$. By the two-sided matrix Bernstein inequality ([Tropp](https://arxiv.org/abs/1004.4389)), $`O(L\log(2D)/\Delta^2)`$ independent draws suffice for the existence of an average within $\Delta/8$ for each test.

For the general input statement, sample a **single** list of $s$ indices by the norm distribution above. For each test $j$ use the scalar weights $`q_j(y)`$ on these same samples to form its approximant. Matrix Bernstein controls one test but a union bound would cost $\log M$. Instead approximate **every** test by using the finite-dimensionality of the input operator space for a preliminary coarse bound on this logarithm: a $`\Delta`$-packing of Hermitian contractions in operator norm has size at most $`(1+2/\Delta)^{D^2}`$ by volume. Thus $`s=O(LD^2\log(2D/\Delta)/\Delta^2)`$ suffices simultaneously, including for the extra test with weights all one. This gives an alphabet of polynomial size because $L\le D$ by trace. The empirical total has norm at most $1+\Delta/8$. On this fixed alphabet apply the first, single-test existence argument again, now using the empirical uniform distribution and the same scaled atoms, with second moment at most $2LI$. Every original test is within $\Delta/4$ of one of $`(1+s)^{O(L\log(2D)/\Delta^2)}`$ discrete averages, proving (1). Only this last two-stage argument is required.

## Application to channel mixtures

For a mixture factored as $`\mathcal N=\sum_s p_s\mathcal D_s\mathcal E_s`$ via dimensions $`b_s`$, expose the independent branch string to the decoder, which only helps. Ignore strings with $`\sum_j\log_2 b_{s_j}>n(\sum_s p_s\log_2 b_s+\delta)`$. Their total probability tends to zero. Pull the common joint measurement on each retained string back through the decoders, obtaining a POVM on a space of dimension $`\prod_j b_{s_j}`$. Pull it further back through the encoders and multiply by the string probability. These are the $`A_y`$, with the string included in $y$. The second pullback is unital positive, so the sum of norms on the string is at most its probability times the intermediate dimension by trace. Thus

$$
L\le 2^{n(\sum_s p_s\log_2 b_s+\delta)}.
$$

If the sum of the two worst errors stays below $1-\epsilon$ on a subsequence, the retained tests are separated by at least $\epsilon/2$ in operator norm for large lengths there, by testing on the corresponding input state. Apply (1) with $`D=d_A^n`$, then let $\delta\downarrow0$. This proves the strong converse without assuming product encodings, product decoding or a bound on the common POVM's cardinality.

For the flagged subset channel, $`b_S=\prod_{i\in S}d_i`$. Uniform independent computational basis letters give that much average classical mutual information on the flagged classical channel. Classical coding and the standard transmission-to-simultaneous-ID lower bound ([Löber](https://arxiv.org/abs/quant-ph/9907019)) match the converse. This covers quantum outputs even though achievability uses classical letters. Compare the [dimension converse](https://arxiv.org/abs/2306.12416) and the [product-measurement depolarizer result](https://arxiv.org/abs/2603.29987).

Run **python3 -IB check.py** for exact finite checks of branch truncation and the norm budget. The unrestricted equality for every finite quantum channel remains open.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
