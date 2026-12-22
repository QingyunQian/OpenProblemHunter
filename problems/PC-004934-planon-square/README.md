# PC-4934 | Realization at odd prime-square exponent, including nonfree fusion modules

**Theorem.** In the one-orientation, finitely generated planon-only setting of [Wickenden, Shirley, Beaudry and Hermele (WSBH)](https://arxiv.org/pdf/2506.21773), with exponent dividing $p^2$ for an odd prime $p$, perfectness suffices for realization after finite cell enlargement. The Hamiltonian can be taken to be a finite-range commuting Pauli projector model. Together with the compactification obstruction of WSBH this gives the criterion in this class. Orthogonal primary decomposition extends the sufficiency statement to odd cube-free exponents.

This is a partial answer to the arbitrary-planarity problem. WSBH Theorem 9.8 already treats prime exponent. Their Section 10 singles out prime squares. The new steps here are a normal form using **saturation** and a uniform local realization of its Laurent matrix. For physical context see also [Ellison et al.](https://arxiv.org/pdf/2112.11394), who use toric-code condensation for finite twisted doubles. We check the local operators and point sectors on the infinite stack directly.

## 1. Reducing the perfect pairing

After coarsening in-plane translations as in WSBH, put $R=(\mathbb Z/p^2)[t^{\pm1}]$, $k=\mathbb F_p[t^{\pm1}]$, with involution $t\mapsto t^{-1}$. The transverse variable is $t$. Write the Hermitian pairing with numerator in $R$, denominator $p^2$ suppressed, conjugate-linear in the first input. Its coefficients give the pairings with translates. Perfect means it identifies $S$ with its conjugate dual over $R$. The quadratic spin is fixed by the mutual form at odd exponent (divide its diagonal by two in the odd-primary group).

Let $T=S[p]$. Both $T$ and $pS$ are finite-rank free $k$-modules. Indeed $S$ embeds by pairing with generators in a finite sum of copies of $R$, and $R[p]=pR\simeq k$, a PID as a coefficient ring after identification of modules. Define $L$ to be the saturation of $pS$ in $T$, i.e. the elements some nonzero Laurent polynomial over $k$ sends into $pS$. Then $T=L\oplus U$ over $k$, because $T/L$ is torsion-free. We have $L\perp T$ by sesquilinearity and torsion-freeness of $pR$ over $k$. Also $L^\perp=T$, since orthogonality to $pS$ already implies $px=0$.

Every functional $L\to pR$ extends to $S\to R$. First extend over $T$ by zero on $U$. Lift a $k$-basis of $S/T\simeq pS$ to elements $w_i$ of $S$. For the extension choose any values on $w_i$ whose $p$-multiples are the prescribed values on $p w_i$. These are the only compatibility conditions, since a relation modulo $T$ forces every coefficient of $w_i$ to be divisible by $p$. By perfectness this gives a perfect duality between $S/T$ and $L$ with values in $pR$.

The restriction to $U$ divided by $p$ is perfect over $k$. To prove surjectivity, prescribe a functional on $U$ and zero on $L$, extend as above, and represent by some $s$. Then $s\in L^\perp=T$, so its $U$ component realizes the functional. A surjective square matrix over $k$ is invertible. In particular the radical on $T$ is exactly $L$.

Split $U$ off orthogonally by subtracting its representing vectors. By WSBH Theorem 9.8 its perfect prime form is a stack of constant layers. One can realize these after grouping four identical layers. Diagonalize over $\mathbb F_p$. For each fourfold diagonal coefficient choose $a,b$ with $a^2+b^2=-1$ (two sets of $(p+1)/2$ residues intersect). The vectors $(1,0,a,b),(0,1,-b,a)$ span a totally isotropic half-space. Pair with its dual and subtract half the dual Gram to obtain two hyperbolic pairs, realized by ordinary $p$-toric codes.

In the complement take a basis $y_i$ of $L$ and dual lifts $x_i$ of $S/T$. With matrix $D=D^*$ the remaining pairing is

$$
 B(x_i,x_j)=D_{ij},\quad B(y_i,x_j)=p\delta_{ij},\quad B(y_i,y_j)=0.
$$

The presentation is $p y_i=0$ and $p x_j=\sum_i D_{ij} y_i$, by pairing with all $x_i$. It is complete by independence first modulo $L$ and then inside $L$. No unit determinant of $D$ is required. Put $H=D/2$ in $R$. As an operator on layer-indexed finite columns $H$ is a finite-band symmetric convolution, including its internal indices.

## 2. The local model

Take one square-lattice $\mathbb Z/p^2$ toric code per index and layer. Use additive notation for labels of products of checks, with eigenphases in units $1/p^2$. At planar site $v$ associate the star $A_v$ and the face $B_v$ with lower left corner $v$. Use horizontal and vertical edges oriented right and up, $ZX=\exp(2\pi i/p^2)XZ$, star X on outgoing edges and inverse on incoming, and Z around a face counterclockwise. A direct Z string transports electric charge along its path. A dual X string oriented right uses inverse X on the crossed edge, one oriented up uses X. It transports magnetic charge with the same sign convention. Parent charge pairs $(a,b)$ braid with $(a',b')$ by the numerator $a^T b'+b^T a'$ in real-space indices.

Keep the following commuting checks (take projectors onto eigenvalue one).

* $A^p$ and the products denoted $B+H A$ at each site, one per index.
* On every oriented positive edge from $v$ to $v+e$, a hop $J_i$ transporting the pair $(p e_i,-pH e_i)$, with $e_i$ a transverse/internal unit. Use the direct edge and the parallel dual edge between the associated faces.

The kept parent checks see zero charge of a hop at each endpoint. Any two hops commute since both have exponents divisible by $p$. Around a planar unit square the oriented hop product is

$$
 B_v^p\ A_{v+\delta}^{-pH},\qquad \delta=(1,1),
$$

componentwise. Indeed the dual square encloses the shifted vertex. This product is generated by the kept parent checks. There are no phase anomalies, since all hop factors commute individually at exponents divisible by $p$, and the parent stars and faces commute. A finite relation with parent checks must have closed hop chains modulo $p$ by its electric endpoints. In the infinite plane finite closed chains are sums of face boundaries, giving precisely the displayed reduction. The remaining parent relations have no scalar phases. Equivalently one can project a parent ground state onto the hop invariants. Each finite product of these projectors has positive expectation there by the closed-chain argument. On large periodic boxes the same projection works using the parent CSS ground state uniform on the star orbit of the zero configuration. All contributions are zero or positive because every X and Z power in the hop products is divisible by $p$. This is a frustration-free local commuting-projector Hamiltonian with a size-independent gap of at least one in projector units.

There are no spurious bounded logical operators. A finite Pauli commuting with the kept parent checks has parent charges $(p s_v,-pH s_v)$ with $\sum_v s_v=0$ modulo $p$. Cancel them by hops along finite paths. The residual commutes with all parent checks, so is a product of stars and faces by planar cycle filling. For coefficients $(u_v,w_v)$ of these products, commutation with the hops says $u_v-Hw_v$ is constant modulo $p$ along every plane, hence zero by finite support. These are exactly kept products. All fillings can be made in a bounding box with bounded extra transverse spread.

## 3. Accounting for all localized charges

Record eigenphases of $A^p$ and $B+HA$ as $p d_v,c_v$ with $d_v$ modulo $p$ and $c_v$ modulo $p^2$. Any finite hop violations can first be removed locally, one edge and index at a time, with X powers on direct edges. They affect only the specified hop among the hop checks. In this gauge the square relation says

$$
 c_v=H(d_v+d_{v+\delta})\pmod p.
$$

Thus the totals $d=\sum_v d_v$, $c=\sum_v c_v$ obey $c=2H d\bmod p$. Totals are invariant under every finite Pauli, since the parent electric and magnetic charges each sum to zero. This also makes the initial removal independent of choices at the level of totals.

Conversely, a finite pattern satisfying the square relation with zero totals is locally creatable. Lift $d_v$ to finite $a_v$ modulo $p^2$ summing to zero (adjust one entry by a multiple of $p$ in each component). Put $b_v=c_v-Ha_v$. Both parent charge patterns sum to zero and can be made by finite strings. Their hop violations have vanishing curl by the square relation. A finitely supported closed edge cochain on the square plane is a gradient of a finitely supported vertex function, by path integration from infinity. The parent stars supply arbitrary such gradients of hop phases in multiples of $p$, without changing $d_v,c_v$. This removes the violations. For general local operators use the Pauli expansion, since a nonzero matrix element between two definite syndromes requires at least one Pauli with that syndrome change.

All allowed totals occur as endpoints. Take any lift $a$ of $d$ and write $c=2Ha+p s$. Place the electric endpoint $a$ at $v$, magnetic $Ha$ at $v-\delta$ and magnetic $p s$ at $v$. This satisfies the local square relation. Transport by the corresponding parallel parent paths, correcting hop phases by the same gradient argument. For a straight unit step the correction has bounded support, so it gives a local mover. General paths are concatenations. A widely separated opposite endpoint can be sent to infinity. The construction uses only finitely many neighboring layers.

Equivalently the group is the quotient of parent pairs $b=Ha\bmod p$ by the hop subgroup $(p r,-pH r)$, via $(a,b)\mapsto(a\bmod p,b+Ha)$. Braiding is inherited from the parent strings. In a crossing away from endpoints the star corrections commute with the opposite string since it has no electric endpoint there, and the corrections commute mutually. Use separated endpoints and paths crossing once with separation from all other path segments greater than the bounded dressing width. The small shifts do not change the oriented crossing number. The quotient therefore has generators $x_i=(e_i,H e_i)$ and $y_i=(0,p e_i)$ in parent notation. They have exactly the relations and pairings of Section 1, for all translates. The nonzero finite patterns of totals cannot be periodic under any nonzero transverse translation, so no extra mobile point sectors enter.

## 4. Checks and scope

For distinct primes the primary summands are mutually orthogonal by coprimality, and perfectness restricts to each. Stack the constructions using a common cell. We have not settled higher prime powers, the general even case or multiple planon orientations.

Run `python3 -I -B verify.py` for explicit edge, curl and commutation checks with $H=t+t^{-1}$ and `python3 -I -B audit.py` for independent quotient enumeration on small transverse cycles. The proof concerns the infinite lattice. These finite tests check signs, shifts and charge counting.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
