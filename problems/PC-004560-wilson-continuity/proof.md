# A translation-continuity obstruction on a fixed physical torus

The obstruction is to a faithful continuum limit of the closed symmetry operators. It works even along an anomalous subsequence, even with an infinite-dimensional limiting ground space, and does not use a bound on the number of continuum fields.

## Microscopic input

On the periodic ground space the same-sublattice vertical Pauli lines are commuting involutions. By the product of stabilizers in a column [Eq. (4.2) of the model paper](https://arxiv.org/abs/2406.19275),
$$W_i W_{i+e} W_{i+f}=1$$
for the three corners of an elementary triangle (choose the appropriate orientation on each sublattice). In an anomalous sector some closed membrane $M$ anticommutes with a line $W_i$. Translating a nontrivial pair lets the line pass through a chosen site. These are ground-space relations, not identities on arbitrary excited states.

## Continuum assumptions and theorem

Keep torus periods fixed and take lattice spacing $a\to0$ in all directions. Embed ground spaces isometrically into a common Hilbert space, with image projections $P_a$ tending strongly to identity on the limiting sector. Extend operators by zero off the images. Assume the chosen bare line and its translates through physical displacements tending to zero have a common weak operator limit which is unitary on this sector. This follows, for example, from convergence of the line to a unitary and strong convergence to identity of translations by a vanishing lattice step and their inverses. It is the single-valued, translation-continuous assignment of a sharp Wilson operator to a physical line. Require the paired membrane also to survive as a unitary weak limit, or require the limiting algebra to retain anticommutation of these lines with a nonzero membrane.

Every such weak limit is strong: for each vector expand the squared norm of the difference, using the contraction bound and unitarity of the limit. Products of uniformly bounded strongly convergent sequences converge strongly. Passing to the limit in the involution and triangle equations therefore gives
$$W^2=1,\qquad W^3=1.$$
Hence $W=1$. Anticommutation forces $M=0$, a contradiction. In fact if both operators converge and the line tends strongly to identity, even the **weak** limit of the membrane must vanish by testing matrix elements, using self-adjointness of the line.

There is a quantitative finite-cutoff witness. On any ground vector $\psi$ the triangle relation and commutation give
$$\|(W_i-I)\psi\|\le\|(W_{i+e}-W_i)\psi\|+\|(W_{i+f}-W_i)\psi\|.$$
Use $W_i=W_{i+e}W_{i+f}$ and insert $W_i^2$. For a normalized negative eigenvector of $W_i$, at least one adjacent difference is at least one. Such eigenvectors exist whenever an anticommuting membrane does. Thus **operator-norm** continuity fails uniformly, even without choosing a common Hilbert space. The same triangle equation holds at separations $2^j e,2^j f$ by squaring the translation polynomial over $\mathbb F_2$.

## Which sizes matter

For equal planar periods with $L=2^n$, the last relation at separation $L$ makes every line trivial. For $L=2^n-1$ a row of binary membrane data propagates by $1+x$ in $\mathbb F_2[x]/(x^L-1)$ up to orientation. Since $(1+x)^{L+1}=1+x$, the image of $1+x$ is fixed by $(1+x)^L$. Conversely a fixed vector lies in that image. The image has dimension $L-1$ because the kernel consists of constant binary rows. This recovers the nontrivial planar rank on this sequence; the two sublattices give the two sets of pairs as in the microscopic count. Both sequences approach the same physical torus with vertical spacing also tending to zero. A finite residual species twist can in principle change the coalescence assumption, but bounded ground dimension cannot then faithfully realize an unbounded number of independent Pauli pairs: their joint eigenvalue signs are flipped independently, requiring dimension at least $2^{L-1}$ already for one set.

Thus a continuum theory satisfying the stated operator assumptions cannot retain the required algebra and mobility together. The proof does not exclude discontinuous translations on line labels, lattice-sequence decorations, singular distributional lines without unitary limits or a limit retaining only a quotient. The conclusion is stronger than incompatibility of two ground-state counts, because even restricting to the nontrivial sequence does not cure the local coalescence obstruction.

## Check

Binary elimination checks the fixed-row dimensions directly.
