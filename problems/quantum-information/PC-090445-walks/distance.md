# Lifting a small quotient solution gives a distance obstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A support bound

Let $A$ be a normal elementary abelian 2-subgroup of a finite group $G$ with $\dim A=d$ and quotient $H$. Use a bar for the quotient map of binary group algebras. Let $M,W$ be matrices over $\mathbb F_2[G]$ acting by left multiplication. Suppose $M$ is invertible and each column of $(M\ W)$ contains at most $s$ group terms in total. For group-algebra vectors write $|\cdot|$ for total binary weight. Given any
$$
               \bar M z=\bar W x,\quad x\ne0,\quad l=|x|+|z|
$$
over the quotient, there are $X\ne0,Z$ upstairs with
$$
           M Z=W X,\qquad |X|+|Z|\le l\,2^{\min(d,\lfloor sl/2\rfloor)}.    \tag{1}
$$
The conclusion about solving the upstairs equation holds even without invertibility. Here a lift means choosing a nonzero word upstairs associated with the quotient solution. Its projection by summation in the quotient can be zero.

**Proof.** Choose a representative of every quotient element, giving vectors $x',z'$ of unchanged weight. Expand $M z'+W x'$ as a list of at most $sl$ terms. Within each row and each quotient fiber the length is even. Pair the terms there arbitrarily. For every pair $[a],[b]$ include $a^{-1}b\in A$ among the generators of a subspace $U\le A$. Thus $\dim U\le\min(d,\lfloor sl/2\rfloor)$. With $N_U=\sum_{u\in U}[u]$ we have $[a]N_U=[b]N_U$. Right multiply both vectors by $N_U$, obtaining $X=x'N_U$, $Z=z'N_U$. This kills the whole residual and commutes with the matrix action. The distinct original positions within each coordinate were in different quotient fibers. Their copies are disjoint, so the weight of each vector is multiplied by exactly $2^{\dim U}$ and $X$ stays nonzero. This proves (1). The same statement for right translations follows by inverting all addresses.

## Consequence for the Tanner line construction

Use [Yu and Qian, §6.1](https://github.com/hmyuuu/OP/blob/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-90445/proof.md). We recall the required hypotheses to make the scope explicit. The two line maps are $Q_A,Q_B$ over the mutually commuting translation algebras, and the CSS encoding map on X labels is $E=Q_A^{-T}\boxtimes Q_B$, with inverse transpose acting on Z labels. The two free label sets are nonempty, with the free-by-free input coordinates at every group address serving as the logical inputs. The label sizes are fixed. On either line use the decomposition $Q=(C\otimes I)S$ with $C$ a fixed invertible local matrix and $S$ adding the pivot correction into the second register. Thus on free inputs $x$,
$$
 Q(0,0,x)=(C\otimes I)(0,M^{-1}W_f x,x),\qquad
 Q^{-T}(0,0,x)=(C^{-T}\otimes I)(0,0,x).
$$
Here $M,W_f$ are the original pivot and free blocks before multiplying both on the left by the inverse of the augmented pivot. Their column term counts are bounded for fixed labels.

Apply (1) with $W=W_f$ on the B line. Place its nonzero $X$ on the free B labels with one free A label fixed. This is a nontrivial logical X input, possibly a product of single logical X operators. The B map sends it to weight $O(|Z|+|X|)$ by the formula. The A label has stayed free and $Q_A^{-T}$ changes that weight by at most a constant factor. Thus the resulting code distance satisfies
$$
           d_{\rm code}\le C_0\,l\,2^{\min(d,\lfloor sl/2\rfloor)}.         \tag{2}
$$
For the A line use a logical Z input and $E^{-T}=Q_A\boxtimes Q_B^{-T}$ instead. This uses just the indicated line formulas and the free logical coordinates, without an assumption on column cancellations in products.

**In particular**, if even one of the two pivot inverses after projection to $H$ has uniformly bounded column weight, the code has bounded distance. Choose a unit free input in the quotient and solve for $z$. Its weight is bounded by the product of the two column bounds for $\bar M^{-1},\bar W_f$. This applies when the full pivot is $I+T$ as in [the walk construction](walks.md), since every $N_{U_e}$ there maps to zero. It also applies after bounded changes of labels or other factors if the projected inverse still has bounded columns. No growth assumption on $|H|$ is needed for this bounded-distance conclusion.

More generally a code of distance $\Omega(|G|)$ requires $|x|+|z|=\Omega(|H|)$ for every nonzero free solution on each quotient, by using the exponent $d$ in (2). The smaller exponent matters at low weights, giving a bound independent of the kernel size for fixed $l,s$. The dense inverse in [the example](dense.md) does not avoid (2).

This leaves open inverses with substantial quotient action, including a product with a dense quotient inverse. The estimate concerns the specific line presentation and the indicated quotient. It is not a general Clifford circuit lower bound.
