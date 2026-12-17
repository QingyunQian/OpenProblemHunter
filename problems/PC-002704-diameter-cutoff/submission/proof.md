# Local indistinguishability can fail at the original diameter cutoff

**PC-2704 · Negative result for the same-cutoff question · 17 December 2026**

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou)

Developed with OpenAI Codex. See the work log for scope and verification.

## Claim and scope

Consider the square periodic spin lattice of side $L=4q$, $q\ge3$, with graph distance. Set $b=1/4$. There is a finite-range Hamiltonian with uniformly bounded local strength and a nearest-neighbor two-site perturbation such that

- the initial ground space is fourfold degenerate and exactly indistinguishable on every set of diameter at most $bL$,
- the path has zero splitting and a spectral gap of at least one for all $s\in[0,1]$,
- at $s=1$ a norm-one observable on a row segment of diameter $bL-1$ has expectations $1/\sqrt5$ and $-1/\sqrt5$ in two ground states.

This concerns the universal implication at the **same prescribed** $b$ on both sides. The example is inhomogeneous, with bounded on-site dimension, and admits any smaller fixed fraction in the large-size limit. It is compatible with [the strict inequality in the accepted proof for #461](https://github.com/DTitovAI/physics-commons-research/blob/a71e546feca8d57304f8ad3bd46299b3213fe0ce/pc-2704/proof.md). In particular, this does not demonstrate a loss of the topological phase. The fourfold ground band is related along the path by a bounded-support unitary, as can also be seen from the two-level calculation below.

## 1. A finite-range realization on the physical torus

Use the toric code on an abstract $m\times L$ torus with $m=2q+1$, vertices $(t,y)\in\mathbb Z_m\times\mathbb Z_L$. Label outgoing horizontal and vertical edge qubits $h_{t,y}$ and $v_{t,y}$. Store **both outgoing edges** at physical site $(f(t),y)$, with $t$ taken in $0,\ldots,2q$ and

$$
f(t)=
\begin{cases}
t,&0\le t\le q+1,\\
2q+1-t,&q+2\le t\le 2q .
\end{cases}
$$

The physical column sequence is $0,1,\ldots,q-1,q,q+1,q-1,q-2,\ldots,1$. Each column appears at most twice and neighboring abstract columns are separated physically by at most two lattice spacings, including the wraparound. Give every site four qubits, using separate slots for preimages. Freeze unused qubits in $|0\rangle$ with individual penalties $2|1\rangle\langle 1|$.

Write $A_u$ for the product of $X$ around a vertex and $B_p$ for the product of $Z$ around a face. Take

$$
H_0=\sum_u (I-A_u)/2 + \sum_p (I-B_p)/2 + H_{\rm freeze}.
$$

The horizontal and vertical edges meeting at an abstract vertex have physical tails offset by at most two columns and one row. The same bounds apply to plaquettes. Every term has physical graph diameter at most three. Each site participates in a bounded number of terms. The two independent global relations among the checks give a four-dimensional ground space. Each type of violation occurs in pairs. A single-edge $Z$ creates a pair, so the unperturbed gap is exactly two.

## 2. Why all initial sets of diameter at most $q$ are correctable

Such a set cannot touch both columns $0$ and $q+1$, whose distance on the physical torus is $q+1$. It also misses at least one row, since two opposite rows have separation $2q$. A Pauli with nonzero ground-space compression must commute with every check. Up to its phase, its $Z$ part consists of primal cycles and its $X$ part consists of dual cycles.

A horizontally winding primal cycle uses a horizontal edge across every abstract column cut. A horizontally winding dual cycle crosses a vertical edge in every abstract column. Either support must meet both extreme physical columns. In the vertical direction the corresponding two statements force every physical row to appear. No winding cycle fits. This reasoning applies to arbitrary, even disconnected, supports and to products containing $Y$. Contractible cycles contribute stabilizers. The frozen factors have rank-one ground projections. The logical horizontal row below has diameter $q+1$, so the integer cutoff $q$ is sharp. By linearity every operator on the set compresses to a scalar. The homological characterization used here is standard, see [Kitaev, 1997 preprint, pp. 3–4](https://arxiv.org/pdf/quant-ph/9707021#page=3).

## 3. The perturbation and exact spectrum of the ground band

Fix row zero. Define

$$
\overline Z=\prod_{t=0}^{m-1} Z_{h_{t,0}},\qquad
F=Z_{h_{q,0}}Z_{h_{q+1,0}},\qquad
H(s)=H_0+\frac{s}{2}F.
$$

The two qubits of $F$ are stored at distinct neighboring sites $q$ and $q+1$. The perturbation therefore obeys the bound in the question for any fixed decay exponent. $F$ creates precisely two star violations since the consecutive edges share one vertex.

The dual vertical $X$ loop crossing the horizontal loop once commutes with every stabilizer and anticommutes with $\overline Z$. Both signs therefore occur in the ground space. Take an orthonormal ground basis $g$ diagonalizing $\overline Z$, with eigenvalues $z=\pm1$. For each $g$, the ordered pair $g,Fg$ spans an invariant plane. The planes are mutually orthogonal, and each has the matrix

$$
\begin{pmatrix}0&s/2\\ s/2&2\end{pmatrix}
$$

with eigenvalues $1\pm\sqrt{1+s^2/4}$. The four lower eigenvalues coincide. By the norm perturbation inequality, the fifth eigenvalue is at least $2-s/2$, while the fourth is at most $s/2$. The lower root is nonpositive and the upper root is at least two, so the four lower roots must lie below the fifth eigenvalue. Thus the gap is at least $2-s\ge1$ throughout. These four vectors exhaust the lower band, with no splitting.

## 4. A shorter distinguishing observable

The Hermitian unitary $O=\overline Z F$ cancels the two outermost edges. Its support lies in row zero from column $0$ to column $q-1$, attaining diameter $q-1$. On the above plane $O=z\sigma_x$. In its lower eigenstate,

$$
\langle O\rangle_{z,s}=-\frac{zs}{\sqrt{4+s^2}}.
$$

At the endpoint the expectation difference is $2/\sqrt5$, so the distance of the compressed observable from any scalar is at least $1/\sqrt5$, uniformly in $L$. Both the strict and the non-strict versions of the same-cutoff claim fail.

For comparison, let $A$ be the star at one endpoint of the two-edge path. Then $FA$ is anti-Hermitian, with $FAg=Fg$ and $FAFg=-g$. The unitary $\exp(\theta FA)$ with $2\theta=-\arctan(s/2)$ rotates every $g$ to its plane's lower eigenstate. Its support has bounded diameter. Conjugation increases the diameter of any overlapping observable by at most a constant. Hence for every fixed $b'<1/4$ the transported observables on sets of diameter at most $b'L$ remain within the initial cutoff for sufficiently large $L$. This explains exactly why the smaller-cutoff formulation survives.

## 5. Independent checks and limits

The companion file `verify_all.py` computes binary ranks for both CSS sectors on the physical complements of either extreme column and one row. Vertical translation suffices for the choice of deleted row. For support $S$, the number of independent logical $Z$ strings modulo stabilizers is

$$
|S|-\operatorname{rank}(H_X|_S)-\operatorname{rank}(H_Z)
+\operatorname{rank}(H_Z|_{S^c}),
$$

where $H_X,H_Z$ are binary check matrices and the vertical bars restrict columns. The other type interchanges $X$ and $Z$.

| $L$ | Active qubits | Encoded qubits | Logical dimensions on each cut, $Z,X$ | Initial loop diameter | Endpoint observable diameter |
|---:|---:|---:|---:|---:|---:|
| 12 | 168 | 2 | 0, 0 | 4 | 2 |
| 16 | 288 | 2 | 0, 0 | 5 | 3 |
| 20 | 440 | 2 | 0, 0 | 6 | 4 |
| 32 | 1,088 | 2 | 0, 0 | 9 | 7 |
| 48 | 2,400 | 2 | 0, 0 | 13 | 11 |

The code checks these finite instances and diagonalizes the reduced block symbolically. The reasoning in Sections 1–4 supplies the general argument. This example makes no claim for a translation-invariant microscopic Hamiltonian or a separately specified clean, uniform square-lattice toric code. It addresses the diameter-based hypothesis in [the public PC-2704 card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-002704). The underlying source [Gong et al., 2017, Eq. (4), Theorem 2 and concluding discussion](https://arxiv.org/pdf/1702.05368#page=3) treats an area law and raises a question about topological order. It makes no same-cutoff assertion of the kind examined here.
