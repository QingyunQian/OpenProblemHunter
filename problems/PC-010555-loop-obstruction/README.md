# PC-10555 | No two-way conversion through a pure state on the torus

**Answer: no.** Let $\rho$ be the normalized flux-free projection of the Gibbs state in the question, $\psi$ any pure state and $\mathcal E,\mathcal D$ the two channels, respectively out of and back into the code. On periodic cubic samples, if the sum of the two circuit light-cone radii is $`o(L)`$, then

$$
 \boxed{\ \liminf_{L\to\infty}\big(\|\mathcal E(\rho)-\psi\|_1+\|\mathcal D(\psi)-\rho\|_1\big)
 \ \ge\ 5/4\ }.
$$

In particular the allowed polylogarithmic depths and ranges cannot work. The result uses the global torus state in the question, including its logical mixture. It holds for every temperature at which that projected ensemble is taken and does not require a gap assumption on the target.

We use the stabilizers and thermal ensemble of [Zhou et al.](https://arxiv.org/pdf/2503.02928), Fig. 1, Eqs. (1)–(2) and Supplement Sec. 2. For related discussion of strong lines and mixed-state order see [arXiv:2610.03864](https://arxiv.org/pdf/2610.03864). The obstruction below is a classical correlation of deformable loops combined with purity. In particular it does not need a classification ansatz, and it would also apply to the analogous logically mixed bosonic ensemble. It makes no claim for a prescribed logical sector or an infinite-space notion of equivalence tested only on bounded regions.

## 1. Deformable bits, without a framing assumption

Work first with binary Pauli vectors, ignoring phases. In the convention of Fig. 1, $`A_v`$ is the X star. Each $`B_f`$ has Z support the boundary of its square and a bounded X decoration. The product on a cube is identity. We record a direct way to get the needed loop representatives even without choosing open fermion hopping signs.

Write $`D(f)`$ for the X mask of $`B_f`$. For each output edge $a$, the squares $f$ with $`D(f)_a=1`$ correspond on the dual lattice to a cycle by the cube relation. The entire cycle lies in a box of constant size around $a$. Fill it by dual plaquettes in that box, which is contractible for large $L$. Dualizing the filling gives a function $`d_a`$ on primal edges such that

$$
 D(f)_a=\sum_{e\in\partial f} d_a(e)\pmod2.
$$

Use the linear map $W$ taking a primal edge chain $z$ to a Pauli with Z part $z$ and X part $`(\sum_{e\in z}d_a(e))_a`$. This has uniformly bounded thickening and $`W(\partial f)=B_f`$ as vectors. Homologous cycles therefore give representatives differing by plaquettes alone. This detail matters because the vertex signs are thermal.

Straight coordinate loops give three logical operators. Each commutes with every local stabilizer, since one can move it away by plaquettes and the checks commute. Similarly they commute with each other by choosing separated parallel translates or skew lines. The three closed dual X membranes through coordinate sections commute with the checks and flip the corresponding loop bits independently by intersection number. Choose Hermitian signs for the three loops and define every other representative used below by multiplying by the plaquettes of a connecting strip. Thus corresponding outcomes agree exactly on the all-positive plaquette sector.

For completeness these checks and the three loops form a maximal commuting Pauli family. There are $3L^3$ qubits. The stars have rank $L^3-1$ by connectedness. The plaquette Z boundaries span a space of rank $`3L^3-(L^3-1)-3`$ since the cycle space modulo boundaries has the three torus homology generators. The loop Z projections add the three missing directions. These independent generators already give rank $3L^3$. This also shows that the argument allows every compatible list of vertex signs.

## 2. A shared random variable that disappears on each component

Take the three coordinate circles through the origin, and a second triple through $`(\lfloor L/2\rfloor,\lfloor L/2\rfloor,\lfloor L/2\rfloor)`$. The two unions are at distance at least $\lfloor L/2\rfloor$ before bounded thickening, including between different directions. Simultaneously read the three commuting loop signs in each union. In $\rho$ the two results agree, and their common law is uniform on eight symbols because each dual membrane preserves the entire thermal and flux projection and independently flips one sign. Denote the joint distribution by $`Q(i,j)=\delta_{ij}/8`$.

Now diagonalize $\rho$ in the complete commuting family above, giving a convex combination of pure stabilizer eigenstates $`\phi_\ell`$. For **every** component the reduced state on the two thickened unions $U,V$ factors exactly, even with any further $`o(L)`$ thickening. To see this take Pauli probes $`P_U,P_V`$. A nonzero expectation of their product implies commutation with the full family. Every local check meets at most one union, so each probe separately commutes with the checks. Every logical loop has a representative disjoint from either given union (one can even use a third triple through a point near $`(L/4,L/4,L/4)`$). Since each probe commutes with all plaquettes, it also commutes with the original logicals. By maximality each probe then has a definite value in the component. Thus the expectation factors. If the product expectation vanishes, the two individual expectations cannot both be nonzero since that would also make both probes definite. Pauli expansion proves factorization.

## 3. Quantitative obstruction

Write $\epsilon,\delta$ for the two full trace norms inside the limit. Since $\psi$ is pure, the test with projector $\psi$ gives $`\operatorname{Tr}(\psi\mathcal E(\rho))\ge1-\epsilon/2`$. By linearity some component $`\phi_\ell`$ achieves at least this same overlap. Hence

$$
 \|\mathcal D\mathcal E(\phi_\ell)-\rho\|_1
 \le \|\mathcal E(\phi_\ell)-\psi\|_1+\delta
 \le \sqrt{2\epsilon}+\delta .
$$

The last estimate follows by decomposing the first state into pure states, using the pure-pair distance formula and concavity of the square root. No purity is assumed of the decoded state.

To strengthen the bound use any fixed number $m\ge2$ of triples, through the diagonal points at coordinates $\lfloor jL/m\rfloor$ for $`0\le j<m`$. The preceding factorization proof applies verbatim. Each check meets at most one enlarged union, each probe has a disjoint representative of each logical to test against, and the separations are at least $\lfloor L/m\rfloor$ before thickening. The backwards cones of the composed circuit are disjoint for sufficiently large $L$ at fixed $m$. Product ancillas and the factorization therefore make the joint output readout on this component a product of distributions $`p_1,\dots,p_m`$. There is no externally shared random seed in the channel model.

On $\rho$ the law instead puts mass $1/8$ at each constant tuple. The total common mass is bounded by

$$
 \sum_{i=1}^8 \min\{1/8,\prod_j p_j(i)\}
 \le 8^{1/m-1}\sum_i\prod_j p_j(i)^{1/m}
 \le 8^{1/m-1}
$$

by interpolation and Hölder. Measurement contracts the trace norm, so $`\sqrt{2\epsilon}+\delta\ge2(1-8^{1/m-1})`$. Since $\sqrt{2\epsilon}-\epsilon\le1/2$, first taking the lower limit in size and then sending $m$ to infinity proves the stated $5/4$ bound.

This rules out a common pure intermediate irrespective of its Hamiltonian or entanglement. The same argument does not rule out either conversion considered separately.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
