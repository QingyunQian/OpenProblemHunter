# Squarefree monomial MUBs force a Fourier pair, excluding dimension ten conditional on Yang et al.

For d = 10 choose one forced frame DPF₁₀. Acting on all bases by (DP)† preserves the coordinate rays as a set and sends the frame to F₁₀ up to column conventions. Eleven MUBs would in particular give four containing that pair. The cited theorem rules this out. This deduction needs no root-of-unity assumption. I have not independently rerun the external computation.

[Yang, Liu, Li and Deng, Theorem B(iii)](https://arxiv.org/pdf/2611.21188v2) excludes four bases containing the standard and Fourier pair in dimension ten. The separate arithmetic test uses the classical self-conjugacy method of [Kumar, Scholtz and Welch (1985)](https://repository.ias.ac.in/110295/) for generalized bent functions. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10738#issuecomment-8138234374).

Suppose there is a complete solution in the sense of the question. The joint eigenbasis of each class is taken in the same reference coordinates in which all error operators are monomial. Here are two restrictions.

1. For squarefree $d$, **the reference coordinate basis itself must be one of the classes' eigenbases**. Every other eigenbasis is a cyclic Fourier matrix with a row permutation and arbitrary row phases, up to column conventions. The row permutations need not agree.
2. For $d=2p$ with $p$ an odd prime and $2^j\equiv-1\bmod p$ for some $j$, at most one of the $d$ flat classes can have, up to operator phases, all its monomial entries and all their eigenvalues in $\mu_{2p}$ in a common reference gauge. More generally at most one flat eigenbasis can be made a Butson matrix of phase order dividing $2p$ in that gauge by column phases. This test applies independently of the dimension-ten nonexistence corollary.

These restrictions refer to monomial classes, without a common group law on the whole error basis. For background see [Boykin et al.](https://arxiv.org/abs/quant-ph/0506089) and the [nice-basis restrictions](https://arxiv.org/abs/quant-ph/0412066).

## Orbit accounting

Write $\mathcal A_i$ for the span of the $d$ commuting monomials in class $i$, including identity. They are independent and simultaneously diagonalizable, so this span is the full diagonal algebra in their eigenbasis. Write $\mathcal P_i$ for the partition of the coordinate indices into orbits of their permutation parts, and $h_i$ for the number of blocks. The coordinate-diagonal matrices in $\mathcal A_i$ are precisely functions constant on blocks, by commutation and maximality. Each coordinate-block projector belongs to $\mathcal A_i$.

For a block $A$ of size $r$, put $w(A)=d/r$. This is an **integer**, even though the given $d$ operators need not form a group. On $A$ the permutation group is abelian and transitive. In its faithful restricted action an element fixing a point fixes all points. Thus each restricted permutation acts either identically or without fixed points. In the identity case the operator is diagonal on $A$ and commutation with transitive monomials makes its diagonal constant there. For the block projector $P_A$, Parseval in the orthogonal class basis yields
$$
 dr=\sum_{U\ \mathrm{in\ class}}|\operatorname{tr}(U^\dagger P_A)|^2
   =r^2\,\#\{U\text{ fixing }A\text{ pointwise in permutation}\}.
$$
The bound is exact and invariant under choice of phases.

For blocks $A,B$ from different classes the traceless parts of their projectors are trace-orthogonal. Hence
$$
 |A\cap B|=|A||B|/d=d/[w(A)w(B)] .
$$
This positive quantity is integral. In particular $w(A)w(B)$ divides $d$.

The traceless coordinate diagonal has dimension $d-1$. To account for it exactly, note that taking the coordinate diagonal of a monomial in class $i$ gives a function constant on its blocks by the same fixed-point argument. Coordinate projection therefore preserves every class span and its traceless part. The traceless parts of all class spans decompose the entire traceless space orthogonally, so
$$
 \sum_i(h_i-1)=d-1. \tag{1}
$$
This projection step is needed. Merely exhibiting orthogonal block subspaces would give an inequality.

## Consequence for squarefree dimensions

Put $m_i=\operatorname{lcm}_{A\in\mathcal P_i} w(A)$. Each divides $d$. If $d$ is squarefree, the intersection divisibility shows the $m_i$ are pairwise coprime. Since $\sum_A1/w(A)=1$, we have $h_i\le m_i$. Now
$$
 d-1=\sum_i(h_i-1)\le\sum_i(m_i-1)
 \le\prod_i m_i-1\le d-1.
$$
The middle inequality is strict if two factors exceed one, by the positive cross term. The unique nontrivial partition has $h_i=m_i=d$ and consists of singletons. The others have one orbit each.

On a transitive orbit choose one simultaneous eigenvector. Its moduli are constant because each monomial transports them, so it is flat. Dividing any other eigenvector componentwise by this vector gives a common eigenfunction of all the translation permutations. The eigenvalues are now ordinary characters of the faithful regular abelian permutation group since they act on a common nonzero function. The $d$ eigenvectors yield the full character table. A finite abelian group of squarefree order is cyclic. This proves the first assertion.

Conversely, a collection of $d$ pairwise unbiased row-phased row-permuted cyclic Fourier matrices together with the reference basis yields just such a complete monomial system. Conjugate cyclic translations by each row permutation and phase diagonal. Use diagonal clock powers for the coordinate basis. Orthogonality between classes follows by expanding traceless operators in the two sets of rank-one projectors. Thus the reduction is an equivalence.

## Relative phase obstruction

Write two flat frames as $D_iP_i F_d$ and $D_jP_j F_d$ up to column conventions. If their phase vectors agree modulo a common scalar and individual $d$th roots, the overlap of their constant Fourier columns would require a sum $\alpha$ of $2p$ elements of $\mu_{2p}$ with $\alpha\bar\alpha=2p$. Work in $R=\mathbb Z[\zeta_p]$, which contains these roots. Modulo 2 the cyclotomic polynomial is squarefree because it divides $X^p-1$ with $p$ odd. Thus $R/2R$ is a product of fields. Conjugation acts on this ring as the $j$th iterate of Frobenius since $2^j=-1\bmod p$. In each component $\alpha\bar\alpha=0$ forces $\alpha=0$. Hence $\alpha\in 2R$ and $2p\in4R$, impossible in the integral power basis. No assumption on the relative row permutations entered.

If every monomial of a transitive class can be rephased individually to have entries and eigenvalues among the $d$th roots, transport a common eigenvector from a fixed coordinate. Each ratio is a product of such roots. Hence every column can be put in Butson form. A potentially useful distinction is that entry phases alone do not in general control eigenvalue phases.

This eliminates the nontransitive search in all squarefree dimensions and gives a further arithmetic exclusion. Without further input the arithmetic test alone leaves general continuous phases undecided. The conditional exclusion above covers all phases in dimension ten.
