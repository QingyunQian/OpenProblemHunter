# The Clifford hierarchy over a fixed number field

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

This arithmetic appendix proves the finite-word input to the
[expansion obstruction](expansion.md). Logical width $k\ge1$ is
fixed throughout. All statements are projective. Write $q=2^k$,
$p=q^2-1$, and take the Hermitian tensor-product Paulis
$I,P_1,\ldots,P_p$ as an orthonormal basis for the normalized
Hilbert–Schmidt product. Use $\mathcal C_1$ for Paulis up to phase
and $\mathcal C_{j+1}$ for unitaries sending every Pauli into
$\mathcal C_j$ by conjugation. Write
$\mathcal H=\bigcup_{j\ge1}\mathcal C_j$. This union is not assumed
closed under multiplication.

## 1. Spectral input and transfer matrices

For a unitary $U$ define the real orthogonal $p$ by $p$ matrix

$$
 T(U)_{ab}=\frac1q\operatorname{Tr}(U P_b U^\dagger P_a).
$$

Then $T(UV)=T(U)T(V)$ and $T(U^\dagger)=T(U)^\mathsf T$.
The omitted identity is fixed. Thus $T$ determines $U$ up to phase
since an operator commuting with all Paulis is scalar.

We use the following prior observation of
[Wang and Zhang, Lemma D.13(1)](https://arxiv.org/pdf/2610.06402#page=23).
If $J$ is a Hermitian involution in $\mathcal C_r$ and $Q$ is a
Hermitian Pauli, then $(JQ)^{2^{r+1}}=I$. Indeed put $J_0=J$
and $J_{i+1}=J_i Q J_i$. These are Hermitian involutions and
$J_{r-1}$ is a signed Pauli by descent through the hierarchy.
As $J_{i+1}Q=(J_iQ)^2$ and a product of signed Paulis has order
dividing four, the bound follows.

Consequently, if $U\in\mathcal C_h$, $h\ge2$, then

$$
                (U P_b U^\dagger P_a)^{2^h}=I.                 \tag{A1}
$$

The transfer entries are therefore sums of $q$ many $2^h$-th
roots of unity divided by $q$. In particular they lie in
$K_h=\mathbb Q(\zeta_{2^h})$, with $\zeta_m=e^{2\pi i/m}$.
Wang and Zhang also bound the field of definition of a scalar
multiple of the original gate in Proposition A.3. Here we work
directly with its unambiguous transfer matrix.

## 2. Finiteness across all levels

**Proposition.** Fix a number field $K\subset\mathbb C$ containing
$i$, and let $D_K=[K:\mathbb Q]$. Set

$$
     R=2^{1+\lfloor\log_2(qD_K)\rfloor},
     \qquad N=R^{q p^2}.
$$

At most $N$ projective members of $\mathcal H$ have $T(U)$ over
$K$. Each of them satisfies

$$
                  (U P_b U^\dagger P_a)^R=I
                  \qquad (1\le a,b\le p).                     \tag{A2}
$$

To prove this, let $U$ have any finite level, replacing level one
by two if needed. Since
$U P_b U^\dagger=\sum_c T(U)_{cb}P_c$, the matrix
$U P_b U^\dagger P_a$ has entries in $K$. Its eigenvalues have
algebraic degree at most $q$ over $K$, hence at most $q D_K$ over
$\mathbb Q$. By (A1) their orders are powers of two. A primitive
root of order $2^m$, $m\ge1$, has degree $2^{m-1}$ over the
rationals. Indeed $x^{2^{m-1}}+1$ is irreducible by Eisenstein at
two after the substitution $x\mapsto x+1$. Thus every such order
divides $R$. Unitarity gives (A2). Each transfer entry is one of
at most $R^q$ normalized sums and there are $p^2$ entries. This
proves the proposition.

Any specified field can first be enlarged by adjoining $i$. For
the version in which an original gate matrix lies over a given
number field up to a nonzero scalar, it is enough to include the
entries of one such representative and its inverse in the field,
together with $i$. Conjugation by that representative and its
inverse gives the same transfer matrix without using the scalar.

**Consequences.**

* Any finitely generated subgroup contained in $\mathcal H$ is
  finite projectively. A finite generating set lies in a common
  level $\mathcal C_h$ and all word transfer matrices lie in $K_h$,
  even though products need not stay in that level. This uses no
  generalized semi-Clifford hypothesis.
* Given exact algebraic unitary entries, membership in **some**
  finite hierarchy level and the least such level are decidable
  by a finite procedure. Take a number field containing $i$ and
  the transfer entries. If the least level is $j>1$, one can
  choose a Pauli $P$ for which $U P U^\dagger$ has least level
  $j-1$. For $j=2$ this is immediate. For $j>2$ otherwise $U$
  would already be in $\mathcal C_{j-1}$. The new transfer matrix
  $T(U)T(P)T(U)^\mathsf T$ stays over the same field. Iterating
  produces $j$ distinct projective elements, so $j\le N$.
  Test the defining recursion through level $N$ using exact
  algebraic equalities. An upper bound on $D_K$ suffices. No
  useful running time is asserted.

## 3. A uniform bound on a word escaping the hierarchy

Suppose all logical generators lie in $\mathcal C_h$, $h\ge2$.
There is no restriction on their number or on the number fields
of any physical gates realizing them. For $K_h$ the preceding
parameters give

$$
    D_{K_h}=2^{h-1},\qquad R=2^{h+k},\qquad
    L(k,h)=\binom{p+R-1}{R}.                                   \tag{A3}
$$

**Lemma.** If the projective group generated is infinite, some
positive word of length at most $L(k,h)$ lies outside $\mathcal H$.

First, the positive monoid, including the identity, is infinite.
Otherwise each generator has finite order and its inverse is in
that same monoid. If every word satisfied (A2) for every $a,b$,
the transfer-entry counting argument would make the monoid finite.
So some positive word violates (A2) for some pair $a,b$.

We bound the length of a witness with those indices. For a real
column $v\in\mathbb R^p$ define the homogeneous degree-$R$ polynomial

$$
  f_a(v)=
  \operatorname{Tr}\!\left[\left(\left(\sum_c v_c P_c\right)P_a\right)^R\right]
  -q\left(\sum_c v_c^2\right)^{R/2}.
$$

At $v=T(U)e_b$ it vanishes exactly when (A2) holds for $a,b$,
since a unitary has trace $q$ in dimension $q$ only for the identity.
The vector $v^{\otimes R}$ is in the space of symmetric tensors of
dimension $L(k,h)$. The polynomial is a linear functional there,
possibly with complex coefficients. Let $Y_j$ be the span of
$(T(W)e_b)^{\otimes R}$ for words $W$ of length at most $j$.
The initial space has dimension one. If $Y_{j+1}=Y_j$, it is
invariant under left multiplication by each $T(U)^{\otimes R}$,
and therefore already contains every such tensor. Otherwise its
dimension grows by at least one. Thus $Y_{L(k,h)-1}$ spans the
full orbit of interest. A nonzero value of $f_a$ on any orbit
element implies a nonzero value at length at most $L(k,h)-1$.

All word transfer matrices have entries in $K_h$. A violation of
(A2) therefore excludes the word from every finite hierarchy level.
This proves the lemma, with one unit to spare. A simpler bound $N$
would also follow from distinct proper prefixes of a shortest
escaping word.

## Scope and earlier work

The power-of-two order lemma belongs to
[Wang and Zhang](https://arxiv.org/abs/2610.06402).
It is the spectral input to the fixed-field counting argument here.
[Anderson](https://arxiv.org/abs/2212.05398) studies the structure
of groups formed from semi-Clifford and generalized semi-Clifford
hierarchy elements. The conclusions here concern finiteness and
escape length. They do not classify those groups. In particular
we make no assumption that all hierarchy gates are generalized
semi-Clifford, a conjecture refuted by
[de Silva and Lautsch](https://arxiv.org/abs/2609.11903).
Finite generation matters for the group consequence. The proof
does not assert one field or one level for all elements of the
hierarchy without the stated hypotheses.
