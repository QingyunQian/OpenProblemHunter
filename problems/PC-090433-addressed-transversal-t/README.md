# A weight-15 obstruction for individually addressed transverse T gates

For [PC-90433](https://github.com/OpenRSI-Foundation/physics-commons/issues/3548) take any qubit stabilizer code with the specified identities, parameters $[[n,k,d]]$ and **any** stabilizer generating list. Let $w_X(g)$ count X and Y factors only. Then

$$
k\le \lfloor n/d\rfloor+\sum_{g:w_X(g)\ge15}w_X(g).
$$

In particular if every generator has at most 14 X/Y sites, $kd\le n$. For a good family with bounded weight $w$, every such presentation needs linearly many checks with at least 15 X/Y sites. This does not assume CSS, a Clifford encoder, nondegeneracy or a participation bound.

## From gate identities to local binary tests

Work over binary vector spaces. Let $A$ consist of all stabilizer bit flips, and $C$ be the orthogonal complement of the binary pure-Z stabilizers. Then $A\subset C$. Computational strings in the code support are exactly $x_0+C$ for an offset fixed by pure-Z signs. Indeed the diagonal of the stabilizer average is a constant positive there and zero elsewhere. Along each translation by $a\in A$ the amplitudes of a codeword are related by a fixed nonzero phase from the corresponding stabilizer.

A diagonal physical gate preserving the code must therefore have equal entries on $x$ and $x+a$ throughout this affine support. For row $b$ of the address matrix this gives

$$
\sum_{i:a_i=1} b_i(1-2x_i)=0\pmod8.
$$

Take the mixed finite difference under binary translations $u,v\in C$ and divide by four modulo two to obtain

$$
\sum_{i:a_i=1}(b_i\bmod2) u_i v_i=0.\tag{1}
$$

Group physical sites by the nonzero coordinate functionals $c:i\mapsto (x\mapsto x_i)$ on $C$, meaning sites are equivalent precisely when their evaluations on $C$ agree. Zero functionals have fixed bits and can be discarded. Choose one representative for each class $c$. Its **label** $\lambda_c\in\mathbb F_2^k$ is the column sum modulo two of the address matrix over the class. The labels span the entire logical binary space: the fourth powers of the physical gates implement the independent logical $Z_j$ up to scalars, and merging equal coordinates in a Z product changes it only by a scalar on the support. A binary dependence of the merged rows would give a scalar nonempty logical Z product on the fixed encoding.

## A small support calculation

Fix a generator with flip $a$. On the classes $c$ satisfying $c(a)=1$, consider the binary row code of words $(s\cdot\lambda_c)_c$ for $s\in\mathbb F_2^k$. Each word's support $D$ is a set of distinct points in an affine hyperplane, with

$$
\sum_{c\in D}c(u)c(v)=0\quad(u,v\in C)
$$

by (1). In particular its size is even. For a nonempty support the evaluation space of $C$ on $D$ contains the all-ones vector and is self-orthogonal. Its dimension $l$ is at most $|D|/2$. Choosing a basis starting with one, the columns are distinct, so $|D|\le2^{l-1}$. This excludes weights 2, 4 and 6.

Weight 10 is also impossible. Then $l\le5$, so the points embed in the four-cube, with all affine coordinate functions in the evaluation space. Their indicator is orthogonal to every multilinear monomial of degree at most two by the displayed identity. The orthogonal complement is exactly the five-dimensional affine function space: the eleven monomials are independent and products with an affine function have degree at most three, hence even sum. Affine weights are 0, 8 and 16.

Suppose now $w_X(g)\le14$. Discard zero labels, and let the row code rank be $h$. For $h>0$ the sum of its word weights is at most $14\cdot 2^{h-1}$ and at least $8(2^h-1)$, so $h\le3$. Every nonzero label occurs an **even** number of times:

* At rank one this follows from even weight.
* At rank two the three nonzero weights sum to at most 28. The only possibilities up to permutation are $(8,8,8)$ and $(8,8,12)$. Each label multiplicity is half the sum of two weights minus half the third, hence even.
* At rank three all seven weights equal 8. Fourier inversion on the binary three-space gives multiplicity 2 for each nonzero label. Here we identify the column span with $\mathbb F_2^h$, since all its linear forms extend to the ambient space.

At length 15 the binary simplex table already has rank four with unit multiplicities. The small support inference alone cannot simply be repeated there.

## Disjoint representatives

Mark the nonzero labels occurring on a flipped class of any heavy generator ($w_X\ge15$). There are at most the sum in the theorem. For each unmarked nonzero label take the Z product on the representatives of all its classes. It commutes with every check: on light ones by even multiplicity, on heavy ones by absence. These products have mutually disjoint supports. At most $\lfloor n/d\rfloor$ of them are nontrivial logical Paulis. Every logical $Z_j$ is, modulo phases and stabilizers, a product of some unmarked products and some whole marked-label products, by the fourth-power identities. Even if marked products do not commute individually with checks, their images in the ambient binary Pauli space modulo the stabilizer span have total rank at most their count. This proves the inequality.

The problem and comparison with dense codes are from [Lin, Wu and Cheng](https://arxiv.org/abs/2609.35129). The general large-weight existence question remains open. Run **python3 -IB check.py** for exact verification of the short weight tables and Walsh inversion.

## Attribution and reproduction record

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

OpenAI Codex assisted with the research, computational checks and writing. The timestamped [computation log](trace) records development and tests. It is a partial record of the work. A full native session export is unavailable. Original text and data are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), code under [Apache-2.0](LICENSE).
