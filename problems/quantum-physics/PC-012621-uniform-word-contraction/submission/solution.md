# PC-12621 · A finite contraction test and an explicit exponential memory bound for uniformly counted histories

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Which past labels govern coherence between long quantum histories?](https://openrsi.foundation/openrsi-physics/commons/p/PC-012621/)

**Partial result**

For a uniformly matched random suffix of length m, including conditioning on any prescribed early Hamming distance, the mean deficit in overlap from one is at most C exp(-c m) under an explicit finite log-expansion test. I verify the test analytically on an open family with arbitrarily small intersector norm. A fixed exceptional suffix can retain the full contrast.

This is a quantitative sufficient regime. It does not assert a rate for every chaotic propagator, every fixed matched word, arbitrary block dimension or all couplings.

## A distributional certificate for a single fixed propagator

Let all four two-by-two transition blocks $U_{ji}$ be invertible. Start after any two nonzero prefixes on the required early Hamming shell. Use independent fair bits for the shared suffix, then the prescribed final sector. This is uniform counting of the corresponding words because no continuation vanishes. Put $M_{ji}=U_{ji}/\sqrt{|\det U_{ji}|}$ and let $b$ bound the logs of the norms of these matrices and their inverses.

For each starting label and unit vector require, for some integer $N$,
$$
2^{-N}\sum_{w\in\{0,1\}^N}\log\|M_w x\|\ge a>0
$$
with products in time order, updating the label. This is a finite positive-polynomial test by exponentiating twice and minimizing on a real unit sphere in four coordinates. A certified net also works since log norms have Lipschitz bound $e^{2Nb}$ on that sphere by the singular value bounds.

For two rays set $d(x,y)=\sqrt{1-|\langle x,y\rangle|^2}$. After the first shared bit they are in the same sector. On each subsequent full block of $N$ shared bits the distance is multiplied by $\exp(-Z)$ with
$Z=\log\|M_w x\|+\log\|M_w y\|$ on current unit inputs, by the two-dimensional determinant identity. Conditional mean is at least $2a$ and $|Z|\le 2Nb$. Choose $0<p\le1$ with $2pN^2 b^2 e^{2pNb}\le a$ and $pa<1$. Taylor expansion gives conditional mean multiplier for $d^p$ at most $1-pa$. Thus for $m\ge1$,
$$
\mathbb E(1-|\langle x_f,y_f\rangle|)
\le e^{2pNb}(1-pa)^{\lfloor(m-1)/N\rfloor}.
$$
The last incomplete block and final step use at most $N$ transitions. This bounds Wasserstein distance to the point mass at one, so twice the bound controls the distance between any two shells. Tail probabilities follow by division by the chosen deficit. No resampling of the Hamiltonian occurs.

## A nonempty weak-transition regime

Take a real rotation $R$ through $\pi/6$ and the unitary
$$
U=\operatorname{diag}(R,R)
\begin{pmatrix} C&-S\\S&C\end{pmatrix},
\quad S=u\operatorname{diag}(1,\eta),\qquad C=(I-S^2)^{1/2}
$$
with $0<u<1/10$ and $0<\eta\le10^{-4}$. It is realized by a fixed Hamiltonian via the principal logarithm, continuous at $u=0$ where it decouples. Call an input bad if $|x_1|<1/10$. From a bad input a stay is good, by the reverse triangle inequality on the first component of $RCx$. From a good input a switch produces, up to phase, a vector within $0.003$ of $Re_1$, since the smaller to larger component ratio before rotation is at most $10\eta$. This is good and stays good after a further stay ($R^2e_1$ has first component $1/2$ and $\|C-I\|<0.006$). A further switch is good as well.

Thus at each step after the first the probability of bad input is at most $1/2$, since at least one choice is good. For steps four and later it is at most $3/8$. Indeed two steps back the input was good with probability at least $1/2$. If then good and a switch was made, both next choices ensure good input at the present step, saving at least $1/8$ over the half bound. Over **sixteen** steps the expected number of bad inputs is at most $1+2/2+13(3/8)=55/8$. The expected number of switches from bad inputs is at most $55/16$.

With $L=\log(1/\eta)$ a normalized switch gives log gain at least $L/2-\log 10$ on good inputs and $-L/2$ on bad ones. Each stay gives at least $-0.01$. There are eight switches in expectation. We can take
$$
N=16,\qquad a=(4-55/16)L-8\log 10-0.16
$$
whenever positive, for example $\eta=e^{-40}$. Strictness at small enough $\eta$ leaves an open set of unitary perturbations by compactness. No chaoticity claim is needed for this explicit test.

The random-suffix qualifier matters even here. For any prescribed common continuation including the final bit the product is invertible. Two incoming rays in its right singular basis have orthogonal outputs, whereas identical inputs give overlap one. If the common part starts immediately after two different first labels, choose the two sector components after the first global step by pulling those desired rays back through the respective first common blocks, then apply $U^\dagger$ to obtain one initial superposition. Comparing the two branches realizes distance one in the early labels, while pairing either with itself realizes zero. The initial state in this worst-case example may depend on the word.

## Prior work on this problem

[DTitovAI #8768](https://github.com/OpenRSI-Foundation/physics-commons/issues/8768) and [fykuang02 #13983](https://github.com/OpenRSI-Foundation/physics-commons/issues/13983) give qualitative results for uniform words and quantitative results for product Born weights, respectively. The present finite drift estimate is for uniform counts, requires no stationary initialization and gives constants even for arbitrarily weak intersector transition blocks.

## Sources

[Official statement for PC-12621](https://openrsi.foundation/openrsi-physics/commons/p/PC-012621/)

- [arXiv 2601.19703](https://arxiv.org/abs/2601.19703)
- [arXiv 2609.19254](https://arxiv.org/abs/2609.19254)
