# A bulk obstruction from the empty regions in the original multiscale embedding

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Result for PC-2938

Consider the original two-layer family of Balasubramanian, Davydova and Lin (BDL), Theorem 3.16 with the embedding of Section 3 and the large fixed scale of Section 3.4. The comparison is in the same ambient geometry, with open samples containing bulk balls of unbounded radius. Unused volume can be filled with product ancillas at bounded density.

**Obstruction.** No uniformly quasi-local spectral flow of bounded duration can carry a ground state of these open BDL samples to a ground state of a translation-invariant bulk with the following local property. Boundary terms of the comparison sample can be chosen freely in a boundary layer. In particular, a piecewise smooth, uniformly local path with a uniformly isolated finite-volume ground band connecting the endpoint ground spaces is impossible. Section 5 states the scope for paths with boundary modes.

Here is a sufficient local property of the comparison bulk. It is enough to have a fixed translation-invariant interaction of finite range on a lattice with a fixed cell, with positive frustration-free terms, and a sequence of periodic cubes of side $N\to\infty$ such that

1. the periodic ground space $G_N$ has dimension at least two,
2. for some fixed $c>0$, states satisfying all terms inside a cube of side $\lfloor cN\rfloor$ have the same reduced density matrix in its concentric quarter cube, up to trace norm $o(1)$ uniformly over the states.

For the second condition, one may reduce $c$ to ensure that the test cube embeds in the torus, or take $0<c<1/4$ from the start. The requirement is on the local constraint space, so the reduced state includes the restriction of every torus ground state. There is no assumption about the dimension or the excitation content at the open boundary. Section 4 verifies the property for exact translation-invariant stabilizer models with nontrivial periodic code spaces, including examples with fracton order, and for ordinary finite-group lattice gauge fixed points.

The invariant used here is **the existence of arbitrarily large interior cubes that can be put into a pure product state, to vanishing trace error, by a uniformly quasi-local evolution of bounded duration**, allowing extra product qubits. A cube may be shrunk by a fixed factor in testing this property. Composition with an inverse flow and enlarging the ancilla register prove invariance along such flows. In the obstruction we prove the stronger fact that in the comparison bulk even a single sequence of such cubes for a single choice of open ground states is impossible. We never compare the two ground-space dimensions on the given open region.

## 1. Empty cubes at every large scale

We derive the geometric estimate for the embedding used by BDL, without a typicality condition on the choices of perturbations. Write $\lambda$ for the magnification per step and $\ell$ for the subdivision parameter. We use

$$
M=10^4\ell^2,\qquad d=\log_\lambda M<3 .
$$

For the explicit large scales of Section 3.4, $\alpha=1000$, $\lambda$ about $5.4\times10^{24}$ and $\ell$ the smallest odd integer greater than $2001\lambda$, one even has $d<2.44$. This is an upper bound, with no claim of optimal dimension.

The Tanner vertices are partitioned into descendants of old vertices by BDL's local complexes (Section 3.2.2, Eqs. (59)–(72)). In an X step an old Z vertex contributes two points. An old qubit gives a doubled subdivided star of at most seven edges with endpoint connections. An old X vertex has at most $7\cdot4=28$ incident squares by the vertex and edge bounds. Its local complex doubles a subdivision of these squares and connects the boundary copies by a cylinder. For clarity, put $t=(\ell-1)/2$. The total cell count of a subdivided square including vertices and edges is $(2t+1)^2=\ell^2$. Even counting four separate subdivided boundary edges per old square and the entire product of each with an interval gives at most $28(2\ell^2+12\ell)$ cells. The star and point counts are smaller than $M$ as well. All gluing identifications only reduce the count. A Z step exchanges the roles. Hence each vertex has at most $M$ children.

Under the embedding every child is within $C\lambda$ of $\lambda$ times the parent position for one fixed $C$. Indeed the old edges have length at most one, vertices are perturbed by at most $\alpha\lambda$ after magnification, and child locations are interpolated in the perturbed incident squares, including collapsed faces (Section 3.2.1, Eqs. (55)–(56)). After $j$ steps every descendant lies within $C_0\lambda^j$ of the correspondingly magnified ancestor by a geometric sum.

For a ball of radius $R\ge1$, choose $j=\lfloor\log_\lambda R\rfloor$ capped by the number of available steps. Without capping, the ancestors of its vertices lie in a ball of radius $\lambda+C_0$ at the earlier level. There are uniformly boundedly many there by the $(t_{\rm emb},1)$ embedding at **each** level. This density bound on squares bounds the number of incident vertices as well. With capping one uses the fixed size of the seed. Thus the number of final vertices in any such ball is at most $C_1 R^d$.

More generally, for $1\le r\le R$, take $j=\lfloor\log_\lambda r\rfloor$ with the same cap. The ancestors now lie in a ball of radius $R/\lambda^j+C_0$, or are in the seed. Applying the preceding estimate at that level proves that the vertices of the $R$-ball are covered by at most $C_2(R/r)^d$ balls of radius $C_3r$. Constants may depend on the fixed scale. The $r$-neighborhood of these vertices has volume at most $C_4R^d r^{3-d}$. Taking $r=\eta R$ with sufficiently small fixed $\eta>0$ leaves a point in the concentric half-ball at distance greater than $r$ from all vertices. For large $R$, this gives a ball of radius $\eta R$ empty of active qubits **inside every such ball**. In particular there are arbitrarily large interior cubes containing only added product degrees of freedom.

## 2. From an open sample to one torus patch

Use the sup norm on the comparison lattice, grouping degrees of freedom by unit cells. Product padding makes the local registers identical even if the ancilla placements vary. They can be rotated on site to a common pure reference state at the comparison endpoint. The fully padded state in a BDL hole is a pure product there.

Suppose a comparison ground state admits the product property above on a cube of side $R\to\infty$. Denote a disentangling evolution by $U$. We use two standard locality consequences of bounded-time evolution with uniformly rapidly decaying interactions.

* Conjugating a norm-one observable supported on $A$ in either direction can be localized to the $r$-neighborhood $A^{+r}$, with error bounded by a polynomial in $|A|$ times a function decaying faster than any inverse power of $r$. The localized operator can have norm at most one, by conditional expectation.
* Restricting the generator to a cube changes the conjugation of an interior observable by a bound of the same kind in its distance to the exterior. The bounds hold also for the restricted evolution. This follows by the Duhamel comparison of the two evolutions and the Lieb–Robinson bound, summing the omitted interactions that touch the exterior.

Apply the second estimate to the central subcubes below. One can test purity with a single norm-one projector onto the specified product vector, so no exponentially large operator basis occurs.

Boundary terms might favor a few violations of bulk constraints. We find a suitable patch by a variational estimate. Within the product-property cube the original comparison ground state's expectation of the sum of all fully contained bulk terms is $O(R^2)$. To see this, replace its state inside the cube by the restriction of a sufficiently large frustration-free torus state, keeping the exterior marginal and dropping all correlations across the cut. Only $O(R^2)$ bounded crossing terms can increase in energy. Ground-state minimality gives the estimate. The same reasoning allows any fixed-width boundary layer located outside the cube and the interaction range.

Fix a large test torus from the sequence and put $W=\lfloor cN\rfloor$. Take the open sample sufficiently large **after fixing $N$**. Average over disjoint $W$-cubes in the central half of the $R$-cube. Some $W$-cube has internal energy $O(W^3/R)$. The positive sum of the terms inside this fixed cube has a strictly positive smallest nonzero eigenvalue $\gamma_W$ if it has any positive eigenvalues. The weight outside its kernel is at most $O(W^3/(R\gamma_W))$. By taking $R$ sufficiently large the reduced state is within $o(1)$ in trace norm of a state in the kernel, by normalized projection and the pure-state trace distance bound on a purification. No uniform local gap $\gamma_W$ is needed. If the sum vanishes identically, the kernel is the entire cube.

By property 2 the reduced state on the concentric quarter cube now agrees to $o(1)$ with that of **every** torus ground state. Restrict $U$ to this quarter cube. By the second locality estimate its action there puts the inner cube of side $\lfloor W/8\rfloor$ into the designated product state with probability $1-o(1)$. More explicitly, one compares the expectation of the product projector under the restricted and the unrestricted evolutions. The error from restriction is superpolynomially small in $W$. Transplant this restricted evolution to the corresponding quarter cube of the padded torus. The input reduced states agree to $o(1)$, so the same product projector succeeds with probability $1-o(1)$ uniformly for every torus ground vector. The choice of patch and flow may depend on $N$.

Translating the transplanted evolution gives this conclusion at **every** torus location, since translation preserves the whole ground space. None of the disentangling evolutions has to be translation invariant. The construction uses a single interior patch of the open sample.

## 3. A cover by such patches forces rank one

Here is a direct proof for arbitrary ground spaces. Let $P$ project onto the padded torus ground space. For each translated inner cube $C$ write $U_C$ for its transplanted evolution, and $\Pi_C$ for the pure product projector on that cube tensored with identity outside. We have

$$
\|(I-\Pi_C)U_C P\|\le \delta_N,\qquad \delta_N=o(1)
$$

uniformly. Fix $r=\lfloor\sqrt N\rfloor$. Suppose a norm-one observable $O$ is supported on $A\cup B$ with $B^{+r}\subset C$. Localize $U_C O U_C^\dagger$ to $A^{+r}\cup B^{+r}$ with error $o(1)$. This works even for an extensive $A$ because $|A\cup B|=O(N^3)$. Denote the norm-at-most-one approximation by $F$.

Take the product-vector matrix element of $F$ on $C$ and extend it by identity there, obtaining $F_0$ supported on $A^{+r}\setminus C$. The equality $\Pi_C(F-F_0)\Pi_C=0$ and $\|F-F_0\|\le2$ imply

$$
\|P U_C^\dagger(F-F_0) U_C P\|\le4\delta_N .
$$

Conjugate $F_0$ back and localize again. We have replaced $O$ by a contraction supported on $A^{+2r}$ with change $o(1)$ in its compression by $P$. The estimate is independent of $O$ and the dimension of $G_N$.

Partition the torus into $K^3$ cells for a fixed integer $K>32/c$, rounding edge lengths to the neighboring integers. Remove the cells one at a time using the replacement. After $j$ steps the remaining support is contained in the $2jr$-neighborhood of the union of unprocessed cells. At the next step take $B$ to be the $2jr$-neighborhood of the next cell and $A$ the same neighborhood of the remaining cells. Since $K$ is constant and $r=o(N)$, $B^{+r}$ fits inside a translated $C$ for all sufficiently large $N$. After $K^3$ steps the support is empty and the total compression error is still $o(1)$. Thus every norm-one observable compresses to within $o(1)$ of a scalar. The difference of the projectors onto two orthogonal ground vectors has compressed distance at least one from every scalar. This contradiction proves the obstruction.

## 4. Classes of comparison models

**Translation-invariant commuting Pauli models.** If the infinite-lattice stabilizer complex is exact, Haah's Lemma 3.1 in [Commuting Pauli Hamiltonians as maps between free modules](https://arxiv.org/pdf/1204.1063) gives the needed local topological order on diamonds. For any Pauli in the concentric quarter cube either it anticommutes with a nearby check, giving zero compression, or its finite lift centralizes the infinite check set. In the latter case exactness writes it as a product of checks up to a phase. With six polynomial variables for the three coordinates and their inverses, adjoin the inverse relations to the submodule of checks and use a fixed degree-compatible Gröbner basis. Division does not increase total degree. Expressing this fixed basis in the original generators adds only a constant to the maximum degree. The product thus uses checks at $\ell^1$ radius at most $3W/8+O(1)$, inside the $W$-cube. Products have the same signs in the containing cube and on the torus because the lift does not wrap. Pauli expansion proves equality for all reduced states. The obstruction applies whenever the periodic codes encode at least one qubit on an unbounded sequence of sizes.

For example, the trivariate bicycle pair $f=1+x+y+z,\ g=1+xy+yz+zx$ of the cubic code has coprime entries. The irreducible linear $f$ does not divide $g$, as substitution $z=1+x+y$ shows. The kernel of $(f,g)$ is generated by $(g,f)$ by divisibility, with the same argument for the dual. Both vanish at $(1,1,1)$, so summing all translates of either type of check gives a dependence and the code encodes at least two qubits. This gives an explicit fracton example. The same test covers every coprime bicycle pair with a common torus root on an unbounded sequence of periods.

**Ordinary finite-group gauge models.** Take the untwisted lattice gauge model on cubic edges for a nontrivial finite group, imposing flat plaquettes and vertex gauge invariance. A contractible cube of flat edges can be written $a_{uv}=h_u^{-1}h_v$ by path independence. For any matrix unit on the interior half-cube edges, a nonzero matrix element between flat configurations agreeing on the exterior requires the two local flat patterns to be related by gauge transformations at interior vertices alone. Indeed the graph of unchanged exterior edges is connected on its incident vertices, fixing the vertex potentials there up to one common left multiplication. All other vertices have their entire star inside the half cube. If the two patterns have the same boundary potentials up to this common multiplication, the change is implemented by one fixed product of interior gauge transformations on the specified input pattern. The matrix-unit expectation is then the probability of the input pattern by gauge invariance. Those probabilities are uniform over locally flat patterns because gauge transformations at all vertices of the half cube, including its surface, act transitively and their full stars lie in the larger cube. This proves property 2 even for a non-Abelian group. On the torus the trivial connection and a connection with nonidentity holonomy in one direction generate distinct gauge orbits. Their uniform superpositions give two orthogonal ground states. The group of order two includes the ordinary three-dimensional toric code.

## 5. Path hypotheses and remaining scope

For a finite-volume spectral band uniformly separated from the rest along the path, the spectral flow of [Bachmann, Michalakis, Nachtergaele and Sims](https://arxiv.org/abs/1102.0842) has the locality estimates used above for uniformly bounded finite-range interactions and derivatives on a bounded parameter interval. The estimates are uniform in the sample and do not require the path to respect translations. It suffices that the initial band consists of BDL ground states with product ancillas and the final band contains a comparison ground state. Only the preimage of that state is used. The argument also works for a fast-decaying path whenever the spectral flow has the same locality bounds.

There is an extension permitting low-energy boundary levels. Suppose one has a differentiable normalized ground vector $\psi_s$ along the path on a fixed parameter interval, in parallel gauge, with positive finite-size gap $g_L\ge L^{-p}$ above this simple level. The same argument works for a smooth constant-rank ground projection with parallel-transported vectors and the gap above that space. Let $Q_s$ project onto excited levels of energy increase less than a fixed $\Delta>0$. Assume that for every norm-one observable $A$ supported in a fixed interior macroscopic ball (of radius proportional to $L$), uniformly along the path,

$$
\|Q_s A\psi_s\|=O(L^{-\infty}).
$$

Here the notation means faster decay than any inverse power and the hypothesis includes observables supported on the full ball. The number of terms is assumed polynomial in $L$. The usual filtered generator with cutoff $\Delta$ reproduces the derivative of the parallel vector in every direction at energy difference at least $\Delta$. Its Fourier multiplier is zero at frequency zero. Hence the derivative error lies in $Q_s$ with norm bounded by $O((1+g_L^{-1})\|\partial_s H\|)$, by the differentiated eigenvector equation. In differentiating expectations tested against a backwards-transported observable, this residual contributes $O(L^{-\infty})$ for observables in the concentric half ball. The backwards evolution is localized to the original ball with superpolynomial error by the same locality estimate. Integration gives the required transport of the interior reduced state in trace norm. Section 1 supplies a proportional-size empty region there, and Sections 2–3 again give the contradiction. This is a sufficient quantitative condition for the bulk argument, including some paths without a uniform spectral gap at the edge.

A bulk gap with unspecified boundary spectral behavior is not assumed to imply either of these spectral-flow hypotheses. Nor have the local constraint and torus hypotheses been proved for all known field theories and fracton orders. This is a partial result for PC-2938. It concerns the original Section 3 embedding and makes no equivalence assumption involving the later three-layer variant. The dynamical energy barrier and storage time play no part in the proof.
