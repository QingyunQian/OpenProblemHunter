# Exponentially many finite-range charges at negative unit activity

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [profile](https://github.com/QingyunQian)

This addresses the exceptional activity in [PC-90214](https://github.com/OpenRSI-Foundation/physics-commons/issues/2211). [Borisov, #2348](https://github.com/OpenRSI-Foundation/physics-commons/issues/2348) gives the exclusion for other activities. The result below concerns $z=-1$ only. It is independent of that exclusion proof.

**Theorem.** At $z=-1$ the Lie algebra of eventual finite-range additive charges modulo scalars contains a free Lie algebra on generators of exact widths 5 and 9. In particular there are at least $2^j$ linearly independent charges of width at most $23+14j$ for every $j\ge0$. They commute with the transfer matrix. Mutual commutativity is neither required nor true.

## 1. Setting and witnesses

On the cycle use independent binary strings as states and the transfer entries $\mathbf 1_{\{x\cap y=\varnothing\}}\,(-1)^{|y|}$. Each density is summed over all translations, with both indices restricted to the allowed strings. Work with sequences for all sufficiently large cycles, identifying sequences that eventually agree. All widths are finite, independent of the circumference. A scalar can be removed. The width of a nonzero class is the largest length of a word in its canonical expansion.

We use the [Zhang–Cui word basis and local similarity](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/reduction.md). The letters $I,U,D,X$ are the identity, $|1\rangle\langle0|$, $|0\rangle\langle1|$, $|1\rangle\langle1|$. Remove adjacent row occupancies or adjacent column occupancies and trim exterior identities. Surviving translated words are independent for $N>2r$ at maximal width $r$. Indeed, for fixed row-only and column-only occupancies, the indicator functions specifying subsets of the common occupancies form a triangular containment basis. The long gap selects a unique origin for a nonempty word. This also shows that width gives the minimal pre-projection range of the class.

Use the original [range-five charge](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/minus.json), denoted by $a$, and the new [range-nine charge](charge9_1.json), denoted by $b$. The JSON entries are integer coefficients of canonical translation sums. Each witness can be made a single density by padding its words on the right with identities.

The finite input to this proof is checked by [verify.py](verify.py) using only integers. Put $Z_{xy}=[y\subseteq x]$, $J_{xx}=(-1)^{|x|}$, $B(Q)=Z^{-1}QZ$, $Q^\sharp=JQ^tJ$. Inclusion-exclusion gives the transfer $ZJZ^t J$, so commutation is equivalent to $B(Q)=B(Q^\sharp)^\sharp$. The program expands the padded words by the above local rule for $B$, with original neighbors used simultaneously. It compares every coefficient, including the empty one. The rule has output width at most $r+2$, so this is an exact eventual check. It passes on both witnesses. The same program checks the finite leading-coefficient facts used below. No finite-volume extrapolation is used.

## 2. The top term of a commutator

For a charge $P$ of width at most $r$, let $p$ denote the noncommutative polynomial of its length-$r$ words beginning with $U$ and ending with $D$, keeping the full letters. Use ordinary concatenation as polynomial product. The like-end components are those from $U$ to $U$ or from $D$ to $D$.

Take $P,Q$ of widths bounded by $r,s\ge5$, with zero like-end components at these bounds. Then $[P,Q]$ is additive of width at most $r+s$, its like-end components at that bound vanish, and its $U$ to $D$ polynomial is
$$
                             qp-pq. \tag{1}
$$

To prove this, sum over relative displacements of two words. In a matrix entry of a product, the intervening row is required to be independent. It is specified site by site. At a site with two identities the intervening bit equals the common exterior bit. At any other site, at least one matrix unit prescribes the intervening bit. Contradictory prescriptions give zero. A prescribed occupied intervening site forbids occupied intervening neighbors. On an untouched neighbor this inserts the diagonal factor $I-X$ if the condition is not already forced by the initial or final row. Thus an exterior extension can arise only at a shared endpoint of both intervals. Otherwise a prescribed intervening one at that endpoint is also one in the initial or final row, already forcing the untouched neighbor to zero.

Words with at least one untouched site between them commute. For overlapping intervals with distinct endpoints the union has length at most $r+s-1$. If a left or right endpoint is shared, one interval contains the other and the length including any extensions is at most $\max(r,s)+2<r+s$. All contributions are local, and the finite displacement sum gives a translation sum. Commutation with the transfer follows from the commutator identity.

Only adjacent intervals of the full two lengths can contribute at width $r+s$. The seam letters are nonidentity. Independent initial and final rows allow just $DU$ and $UD$. With $P$ on the left and seam $DU$, applying $Q$ first would give adjacent intermediate ones. Applying $P$ first gives intermediate zeros, with the rest of the intermediate row legal on each side. The coefficient in $PQ-QP$ is therefore minus the concatenation coefficient. For $UD$ it is positive. With outer ends $U,D$, the absence of like ends forces the inner seam $DU$. Exchanging the two spatial orders yields (1). A like-ended output would require a like-ended input. The entire argument applies on all sufficiently large cycles with no ambiguity from wrapping.

## 3. Freeness and growth

Both witnesses have zero like-end components at their top widths. In lexicographic order $I<U<D<X$, their $U$ to $D$ polynomials have least words
$$
                  U I^3 D\quad\text{and}\quad U I^7 D
$$
with coefficients $-1$ and $+1$, respectively. Their supports have 5 and 88 words. Neither least word is a prefix of the other.

Consider formal letters $A,B$ of weights $5,9$ and the free associative algebra on them. Substitution by the **negatives** of the two top polynomials is injective. In each weight, products have least words obtained by concatenating the least words of their factors, since each factor has fixed word length. These concatenations are distinct by unique decoding. In a nonzero combination the least of the least words cannot cancel. Distinct weights have different total lengths.

Realize the free Lie algebra as the Lie subalgebra of this associative algebra generated by $A,B$ under commutators. For every homogeneous Lie polynomial of weight $d$, (1) shows inductively that the negative of its length-$d$ oriented polynomial after charge evaluation is exactly the indicated associative substitution. The minus sign compensates for the order in (1). Thus a nonzero homogeneous Lie polynomial gives a charge of exact width $d$. For a nonhomogeneous one, use its highest nonzero weight. This proves freeness, including after taking the quotient by scalars.

Here is an explicit growth bound requiring no dimension formula. In the formal algebra order the letters $B<A$. Start with $[B,[B,A]]$, of weight 23 and least word $BBA$. At each of $j$ stages replace $P$ by either $[P,A]$ or $[P,[B,A]]$. The least words append $A$ or $BA$, since the old least word begins with $BB$ and either competing prefix is larger. These suffix choices decode uniquely. The resulting $2^j$ Lie polynomials are independent and have weights at most $23+14j$. Injectivity proves the claimed bound.

This theorem gives unbounded exact ranges and exponential growth in the space of local conserved operators. It does not imply a commuting family of transfer matrices or a Yang–Baxter construction.
