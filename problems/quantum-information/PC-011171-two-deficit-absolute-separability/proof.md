# Two unequal eigenvalue deficits and absolute separability in every bipartite dimension

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Partial solution to PC-011171

Let $m,n\ge2$, $D=mn$ and $1\ge a\ge b\ge0$. Consider the spectrum proportional to
$$
(\underbrace{1,\ldots,1}_{D-2},1-b,1-a).
$$
**Theorem.** The following conditions are equivalent.

1. The spectrum is absolutely separable.
2. It is absolutely PPT.
3. $b\le 2\sqrt{1-a}$.

In particular the exact threshold for separability of $I-\gamma P$ for **every** rank-two projection $P$ is $\gamma=2(\sqrt2-1)$ in every bipartite dimension. The theorem includes unequal deficits with three distinct eigenvalues, e.g. $a=15/16$, $b=1/2$. For $m=3$ this gives an exact curved region in the spectral problem, for arbitrary $n$. The question for general spectra on $3\otimes n$ remains open.

The proof extends the complementary local filter argument reported for equal deficits on two qutrits by [SuEgg1207](https://isitsolved.com/journal/2612.01697/a-sharp-separability-bound-for-rank-two-subtractions-on-two). The key step for rectangular systems is to find a local operator by intersecting a **linear kernel** with the variety of rank-one operators. One need not find a rank-deficient vector in the plane of the two exceptional eigenvectors. We obtain a more general reduction for any number of deficits.

## A dimension reduction for subtractions

Write $\mathcal S_{m,n}(a_1,\ldots,a_k)$ for the assertion that
$$I-R,\qquad R=\sum_{j=1}^k a_j|u_j\rangle\langle u_j|$$
is separable for every orthonormal $k$-frame in $\mathbb C^m\otimes\mathbb C^n$. The coefficients belong to $[0,1]$. We use the unnormalized separable cone.

**Lemma.** Suppose $m\ge3$, $k\le(m-1)n$ and $k^2\le 2m-2$. Then
$$\mathcal S_{m,n}(a_1,\ldots,a_k)\quad\Longleftrightarrow\quad
\mathcal S_{m-1,n}(a_1,\ldots,a_k).$$

A frame on the smaller space can be embedded into the larger one and a separable operator locally projected back. This proves the forward implication. Conversely fix any frame on the larger space and write $V$ for the isometry with these columns. Consider the complex-linear map
$$M_m(\mathbb C)\longrightarrow M_k(\mathbb C),\qquad E\longmapsto V^\dagger(E\otimes I_n)V.$$
Its kernel has dimension at least $m^2-k^2>(m-1)^2$. Identifying matrices with vectors, every subspace of this dimension contains a nonzero rank-one matrix by [Parthasarathy's product-vector bound](https://arxiv.org/abs/quant-ph/0405077). Equivalently, the projective rank-one variety has dimension $2m-2$ and our projective linear subspace has codimension at most $2m-2$.

Choose such $E=|x\rangle\langle y|$ with unit $x,y$. Adjust phase so $\langle x,y\rangle=c\in[0,1]$. We suppress tensoring local operators with $I_n$. If $c=1$, the frame already lies in $x^\perp\otimes\mathbb C^n$, by $V^\dagger E V=0$, so the result follows by adding a product projection to the smaller instance.

Otherwise set
$$H_1=E+E^\dagger,\qquad H_2=i(E-E^\dagger),\qquad \delta=1-c^2>0.$$
Both satisfy $V^\dagger H_j V=0$. On the span of $x,y$ each has determinant $-\delta$ (the eigenvalues are $c\pm1$ and $\pm\sqrt\delta$ respectively), and each vanishes on its orthogonal complement.

For either $H$ let its two nonzero eigenvalues be $\lambda_-<0<\lambda_+$. Choose a scalar $s$ taking the values $-1/\lambda_+$ and $-1/\lambda_-$ with positive probabilities making its mean zero. Its variance is $1/\delta$. In both outcomes $F=I_m+sH$ is positive semidefinite of rank $m-1$ and
$$V^\dagger F V=I_k.$$
Thus $\sqrt F V$ is an orthonormal frame on the smaller first-factor support. By the smaller-dimensional hypothesis
$$P_{\mathrm{supp} F}\otimes I_n-\sqrt F R\sqrt F$$
is separable. Local congruence by $\sqrt F$ gives the separable operator $F-FRF$ with the tensor identity understood. Averaging over $s$ leaves
$$I-R-\delta^{-1}HRH.$$
Now average over $H_1,H_2$ equally. The result is
$$I-R-\delta^{-1}(E R E^\dagger+E^\dagger R E).$$
Both terms removed here are separable. For instance
$$E R E^\dagger=|x\rangle\langle x|\otimes
(\langle y|\otimes I_n)R(|y\rangle\otimes I_n)$$
has positive second factor. Adding them proves the lemma. This last step uses $R\ge0$, so a signed perturbation is not covered.

## Proof of the theorem

Separability implies positivity of the partial transpose. For necessity of the numerical bound, place the $a$ deficit along $|00\rangle$ and the $b$ deficit along $(|01\rangle+|10\rangle)/\sqrt2$. The partial transpose restricted to the span of $|00\rangle,|11\rangle$ is
$$\begin{pmatrix}1-a&-b/2\\-b/2&1\end{pmatrix}.$$
Nonnegativity of its determinant gives exactly condition 3.

For sufficiency apply the lemma with $k=2$ repeatedly until $m=2$. In that dimension [Johnston, Theorem 1](https://arxiv.org/abs/1309.2006) gives absolute separability exactly when
$$\lambda_1\le\lambda_{2n-1}+2\sqrt{\lambda_{2n-2}\lambda_{2n}}.$$
This is precisely condition 3. The induction is valid at every step, including $m=3$. Equal deficits then give the claimed endpoint by solving $\gamma^2=4(1-\gamma)$.

## Consequences and comparisons

* At $m=3$, the linear inner-polytope condition of [Theorem C in the 2026 purity paper](https://arxiv.org/abs/2611.01492) becomes $2a+b\le2$. Our example $(15/16,1/2)$ violates it since $2a+b=19/8$, yet is absolutely separable at the sharp curved boundary. The normalized spectrum has three levels. This is distinct from the [two-level two-qutrit result of Peng](https://aixiv.online/abs/2612.07688) and includes the equal-deficit two-qutrit case of SuEgg1207 as a special case.
* The result also gives a sharp tradeoff for the two largest eigenvalues $w_1\ge w_2$ of a trace-one block-positive witness. For each $a,b$ above, testing against the top eigenvectors gives $a w_1+b w_2\le1$. In particular $w_1+w_2\le(1+\sqrt2)/2$. This bound is attained by partially transposing the projector onto $\cos(\pi/8)|00\rangle+\sin(\pi/8)|11\rangle$, whose top two eigenvalues are $\cos^2(\pi/8)$ and $\cos(\pi/8)\sin(\pi/8)$.
* For $k\ge2$ deficits the lemma can be applied on both factors until neither dimension exceeds $\lceil k^2/2\rceil$, provided a factor is only reduced when larger than that cutoff. The frame-size condition then holds because $\lceil k^2/2\rceil\ge k$. For example, three arbitrary deficits everywhere reduce to dimensions at most $5\otimes5$. This last reduction does not decide the remaining finite-dimensional spectrum problem.
