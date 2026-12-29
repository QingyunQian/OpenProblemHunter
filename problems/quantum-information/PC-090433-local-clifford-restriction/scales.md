# A logarithmic propagation lower bound in the arithmetic examples

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

We quantify the [Cayley application](cayley.md) and include Clifford circuits before and after certain gates. Use the same metric $d_X$, in which one left step and one right step can be made simultaneously.

## 1. Statement

Take the arithmetic choices in Section 3 below. More generally assume
$$
 G=\operatorname{PSL}_2(\mathbf F_Q),\qquad
 \min(g_A,g_B)\ge c_0\ln Q
$$
for some fixed $c_0>0$ and bounded symmetric generating sets with ordinary Cayley graph girths $g_A,g_B$. Assume $n=\Theta(|G|)$, bounded site multiplicity, input stabilizer generators of fixed radius $r$ and
$$
                           d\ge n^{1/3+\epsilon}
$$
for a fixed $\epsilon>0$. In particular these assumptions apply at linear distance in the two specified good families. All lower bounds below are asymptotic, with constants depending on the fixed parameters.

* A [common-basis](frame.md) unitary inducing a non-Clifford isomorphism in stabilizer coordinates has propagation $\Omega(\log n)$. This includes generalized semi-Clifford unitaries, in particular physical fourth-level gates. For circuits of bounded-diameter gates whose **total** unitary meets the hypothesis, the depth is $\Omega(\log n)$.
* Consider an input Clifford of propagation $t_1$, a tensor product of arbitrary unitaries on disjoint blocks of maximum diameter $b$, and an output Clifford of propagation $t_2$, in this order. For a non-Clifford isomorphism as above,
$$
                              t_1+b+t_2=\Omega(\log n).
$$
There is no restriction on intermediate states inside a block gate. The Clifford circuits can entangle different blocks.
* Let $C$ be a physical Clifford of propagation $t$, and $D$ any computational-basis diagonal unitary of propagation $s$. If $C^\dagger D C$ preserves any nonzero subspace of the input code and has on that subspace an eigenvalue ratio outside the fourth roots of unity, then $s+t=\Omega(\log n)$. This includes an individual T address on even one retained bit, with an arbitrary encoding of the subspace.

Here and in the other notes, propagation refers to conjugation of observables in both directions. A circuit has propagation at most the sum of its layer diameter bounds. The first two statements require an image stabilizer code. The last one only imposes invariance of the selected subspace.

## 2. Counting the exceptional neighborhoods

For sufficiently large $Q$, every nonidentity element has centralizer of size at most $4Q$ in $G$. Take a nonscalar lift $M$ in $\operatorname{SL}_2$. Matrices commuting with it have the form $uI+vM$ by the cyclic-vector argument of [the group calculation](cayley.md). For each $v$ the determinant-one condition is a monic quadratic in $u$. The lifts conjugating $M$ to $-M$ form at most one further coset. This proves the estimate, also in even characteristic.

Choose $D_0>1$ such that the word balls of radius $j$ in either factor have size at most $D_0^j$ for integers $j\ge0$, by padding words with identities. Set
$$
 L=\lfloor \eta\ln Q\rfloor,\qquad
  0<\eta<\min\left\{c_0/4,\frac{3\epsilon}{8\ln D_0}\right\}.
$$
Call a center exceptional when the left-right parametrization fails to be injective on the product of word balls of radius $L+2$. As in [Section 1 of the Cayley application](cayley.md), there are at most $4Q D_0^{4(L+2)}$ exceptional centers. Every other center has contractible induced balls through radius $L$ by the girth assumption and injectivity. Any one ball of radius $L$ in the full metric has size at most $D_0^{2L}$. The union of the radius-$L$ neighborhoods of **all** exceptional centers thus has size at most
$$
                  4Q D_0^{6L+8}=o(Q^{1+3\epsilon})=o(d).
$$
The same bounds on qubit counts hold up to the fixed multiplicity factor. Each individual ball of radius $L$ also has fewer than $d$ sites eventually.

For the common-basis theorem with propagation $s$, take $R_0=\lceil r+17s\rceil+1$ and $R_j=3^jR_0$. The largest required radius including the distance padding is $2R_9+s$. This is at most $L$ for $s\le c\ln n$ with sufficiently small fixed $c>0$ and all sufficiently large $n$. This proves the first statement.

For the middle block product the input after the first Clifford has generators of radius $r+t_1$. Each of its blocks is correctable when $b+t_1\le L$ since the pulled-back operator is contained in a ball of that radius. The output of the middle product is a stabilizer code by undoing the final Clifford. The [block reduction](blocks.md) replaces this product on its input code by a generalized semi-Clifford unitary of propagation at most $6(r+t_1)+9b$. Putting both outer Cliffords back gives a generalized semi-Clifford unitary of propagation at most $6r+7t_1+9b+t_2$ agreeing with the original on the initial code. The first result applies when the total is small enough, proving the second lower bound.

For the third statement work on the Clifford-transformed input code. Its checks fit in radius $r+t$, and the needed correctability assertions follow by enlarging the test regions back by $t$. Specifically, a ball or exceptional union of radius $j$ pulls back into the corresponding region of radius $j+t$. Each single-bit phase difference of $D$ reads at most radius $s$, by conjugating the single-site X operator. Telescoping along the bits from the zero string as in [the propagation proof](propagation.md) writes $D$ as a product of diagonal gates of radius $s$ up to phase. Take $R_0=\lceil r+t+s\rceil+1$ in the [diagonal theorem](README.md). Its proof only needs correctability of the test regions and the flip generator bound. The required enlarged radii fit through $L$ for $t+s\le c'\ln n$ with sufficiently small $c'>0$. This proves the third statement.

## 3. Logarithmic girth for the two choices

**Lifted product.** Use the original fixed-degree nonbipartite LPS graphs in [Panteleev and Kalachev, Example 1](https://arxiv.org/pdf/2111.03654#page=12), before taking the double cover. For fixed prime $\ell$ and primes $Q$ as there, the graph $X^{\ell,Q}$ has girth at least $2\log_\ell Q$ in the quadratic-residue case. See also the [LPS graph parameters on p. 7](https://arxiv.org/pdf/1510.06828#page=7). The [orbit-coordinate assignment](cayley.md) uses this original generating set on both sides.

**Quantum Tanner.** Take the two congruence generator sets in [Dinur et al., Section 6.2 and Claims 6.6–6.7](https://arxiv.org/pdf/2111.04808#page=27) used for the [Ramanujan choice in Leverrier and Zémor](https://arxiv.org/pdf/2202.13641#page=12). Here the base field size $q$ is fixed and odd, and $Q=q^e$. We spell out the logarithmic bound for the field quotients. One can take $e$ even and sufficiently large, and a degree-$e$ specialization of $y$ for which $y,1+y$ are nonzero squares. Indeed take $y=(v-v^{-1})^2/4$ for $v\in\mathbf F_Q^\times$. Then $1+y=(v+v^{-1})^2/4$. Excluding the at most four bad choices for zero values, there are at least $(Q-5)/4$ distinct values of $y$ since each has at most four preimages. At most $e\sqrt Q$ belong to proper subfields containing the base field. Choose any remaining value and reduce modulo its minimal polynomial.

Every unit of the ring $\mathbf F_q[y,1/y,1/(1+y)]$ specializes to a square since it is a product of a constant and integer powers of $y,1+y$, and $e$ is even. The determinant of a specialized quaternion unit is its reduced norm. Thus the image is in $\operatorname{PSL}_2(\mathbf F_Q)$. The first lattice maps onto this group by [Lubotzky, Samuels and Vishne, Theorem 6.6 and Proposition 6.7](https://arxiv.org/pdf/math/0406217#page=21) with matrix degree two. Hence we have an epimorphism of the full arithmetic group by a congruence quotient as required by Claim 6.6 of Dinur et al. Both graphs are Ramanujan and the generator orders separate the two sets for large $e$. This specifies a choice for the lower bound.

By [Claim 6.6(i)–(ii)](https://arxiv.org/pdf/2111.04808#page=29), each of the two generating sets at the lattice level gives the regular tree as its Cayley graph. In particular each nonempty reduced word is nonscalar in the quaternion basis $1,\alpha,z,\alpha z$ of [equation (6.2)](https://arxiv.org/pdf/2111.04808#page=28). Clear the single denominator $1+y$ in each generator. Each of its four polynomial coefficients then has degree at most one, by the displayed generators and constant torus conjugation there. Multiplication uses $\alpha^2$ constant, $z^2=1+y$ and $z\alpha=-\alpha z$, so a product of $j$ cleared generators has coefficients of degree at most $2j$. At least one nonscalar coefficient is nonzero. A word giving the identity in the projective quotient would require every such coefficient to vanish modulo the degree-$e$ polynomial, since the reduced four basis elements still form an algebra basis and the cleared denominators are units. Therefore $2j\ge e$. A shortest cycle gives a reduced word, establishing the required lower bound for both sets.

OpenAI Codex assisted with mathematical development and source checks.
