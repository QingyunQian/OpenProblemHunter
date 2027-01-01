# PC-5462 · Both line-to-point maps for antiunitary reflections, rotations and magnetic glides on full crystalline tori

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Classification of crystalline intrinsic non-Hermitian point-gap topological phases via line-to-point-gap K-theory homomorphisms](https://openrsi.foundation/openrsi-physics/commons/p/PC-005462/)

**Full solution**

I give the two homomorphisms and joint quotient on every stable generator for antiunitary reflections, twofold rotations and magnetic glides, in all dimensions with independent commuting unitary coordinate mirrors. For a spinless magnetic glide in two dimensions the groups (real line, imaginary line, point) are (ℤ², ℤ/2, ℤ ⊕ ℤ/2). The real-line map is parity of the suspended winding onto torsion, the imaginary-line map vanishes, and an intrinsic unit winding remains.

The question asks for explicit crystalline settings without fixing a universal space group. This is a full calculation for the specified family. It does not purport to tabulate all possible magnetic space groups, adjoint constraints or projective cocycles.

## Symmetry settings and conventions

I give a generator calculation for three crystalline settings and their products with independent unitary mirrors. Use the stable groups of differences, keeping the unreduced Brillouin torus, hence also weak and zero-dimensional summands. No spatial symmetry representation is frozen to a finite number of bands.

Take a magnetic generator $A$ with $\phi_A=-1,\ \kappa_A=+1$. Write $A_k=u_k(A)K$, where $K$ is scalar conjugation. On ordinary coordinates its momentum action $\tau$ reverses some circles and fixes the others. The sewing squares to $+1$ or $-1$ in the symmorphic cases. Alternatively, include a distinguished extra reversed circle $x$ and take
$$
 A_{\tau k} A_k=e^{-ix},\qquad
 u_k(A)=\begin{pmatrix}0&e^{ix}\\1&0\end{pmatrix}. \tag{1}
$$
This is the half-translation twist, with the two matrix entries giving one convenient stabilizing block. Its two fixed ends are of opposite Real type. Replacing the twist by its negative just exchanges the ends by translating $x$ by $\pi$.

For example, in two dimensions time reversal times the spatial mirror reversing $y$ acts by $(x,y)\mapsto(-x,y)$, with (1) when that mirror includes a half translation along $x$. Time reversal times a twofold spatial rotation about $z$ in three dimensions acts by $(x,y,z)\mapsto(x,y,-z)$. We also allow any number of extra circles, each reversed by its own order-two linear mirror, fixed by $A$, with all these generators commuting and all mirror signs positive. There are no other twists or adjoints in this family. Either $c_A=+1$ or $-1$ is allowed.

### 1. Identifying the homomorphisms

First set $c_A=+1$. Let $B$ be the real algebra of matrix sections with the specified Real sewing (and take the finite-group crossed product for ordinary unitary mirrors). Equivalently work with equivariant bundles, stabilizing by all ordinary mirror representations. The two descriptions agree by finite-group averaging and the regular representation. Write $K^j(B)=KO_{-j}(B)$. In these conventions
$$
 (K_r,K_i,K_P)=(K^0(B),K^{-2}(B),K^{-1}(B)),\qquad
 (f_r,f_i)=(\eta,0), \tag{2}
$$
where $\eta\in KO^{-1}(\mathbb R)=\mathbb Z/2$ is represented by $-1$.

Indeed polar decomposition gives the point-gap unitary model. The real line gap flattens to a self-adjoint involution $1-2P$ classified by its negative projection. On the corresponding projective module this unitary is minus identity, and on its complement it is identity. This is exactly the external product of the projection with $[-1]$, also for differences. The imaginary gap flattens to a skew-adjoint unitary $J$, the real Bott model for degree $-2$ (orthogonal complex structures, stabilized against a reference). Its image contracts through $\cos t+\sin t\,J$ for $0\le t\le\pi/2$. These flattenings respect antiunitary sewing. One may first collapse the two spectral half-planes to $\pm1$ or $\pm i$ by holomorphic functional calculus and then orthogonalize the complementary spectral subspaces using their direct-sum metric. The metric construction is symmetric under exchanging the two subspaces.

For $c_A=-1$ multiply the Hamiltonian by $i$. This is an isomorphism to the positive-sign problem and interchanges the line gaps. Use this identification for the point generators and interchange the two domain columns and maps in (2).

### 2. Coefficients and the opposite-sign extension

For the symmorphic cases use $D^j=KO^j(\mathrm{pt})$ for square $+1$ and $D^j=KO^{j-4}(\mathrm{pt})$ for square $-1$. Here is the entire table before this shift, with generators $1,\eta,\eta^2$ and a quaternionic Bott generator in degree $-4$, extended by real eight-periodicity.

| $j$ | $0$ | $-1$ | $-2$ | $-3$ | $-4$ | $-5$ | $-6$ | $-7$ |
|---|---|---|---|---|---|---|---|---|
| $KO^j$ | $\mathbb Z$ | $\mathbb Z/2$ | $\mathbb Z/2$ | 0 | $\mathbb Z$ | 0 | 0 | 0 |
| $\eta$ to the next degree | mod 2 | identity | 0 | 0 | 0 | 0 | 0 | 0 |

For (1) use the following $D^j$ for the **entire distinguished circle**, without applying the ordinary reversed-circle rule to it a second time.

| $j$ | $0$ | $-1$ | $-2$ | $-3$ | $-4$ | $-5$ | $-6$ | $-7$ |
|---|---|---|---|---|---|---|---|---|
| $D^j$ | $\mathbb Z$ | $\mathbb Z$ | $\mathbb Z/2$ | 0 | $\mathbb Z$ | $\mathbb Z$ | $\mathbb Z/2$ | 0 |
| $\eta$ to the next degree | 0 | mod 2 | 0 | 0 | 0 | mod 2 | 0 | 0 |

Here is a direct check of the extension and generators. On $0\le x\le\pi$ the matrix algebra is complex in the interior, real at zero and quaternionic at $\pi$, up to Morita equivalence. Reflection defines the other half. The interval exact sequence gives
$$
 0\longrightarrow\operatorname{coker}d_{j-1}\longrightarrow D^j
 \longrightarrow\ker d_j\longrightarrow0,\quad
 d_j:KO^j\oplus KO^{j-4}\to KU^j,
$$
the difference of the underlying complex classes at the two ends. This follows by evaluating paths at the ends, with kernel the suspension of the complex algebra. At $j=0,-4$ the rows are $(1,-2)$ and $(2,-1)$ with compatible generator signs. All other rows vanish by torsion or vanishing target. Thus the free even generators restrict to $(2,1)$ and $(1,2)$. The torsion generators in degrees $-2,-6$ are detected isomorphically at the real and quaternionic ends respectively.

In degree $-1$ the exact sequence alone allows a split extension. A path of unitaries starts orthogonal and ends symplectic. Its determinant starts at $\pm1$ and ends at $1$. The full reflected winding is the phase change along the half path divided by $\pi$. A path $\operatorname{diag}(-e^{ix},1)$ on the half interval, in a basis real at zero, ends at identity and has winding one. A loop supported in the interior gives twice its ordinary winding, and the initial determinant records the winding parity. These facts and exactness make the winding an isomorphism onto $\mathbb Z$. In degree $-5$ tensor the interval algebra by the quaternions, interchanging the two ends up to stable real matrix factors, and reverse the path. This gives the same calculation. Endpoint restriction commutes with $\eta$ and at the detecting real endpoint the coefficient map $KO^{-1}\to KO^{-2}$ is the identity. Hence the two parity entries. All maps into free groups vanish because $2\eta=0$.

### 3. The full torus, including noncyclic products

For each subset $S$ of ordinary circles (exclude the distinguished twisted circle and the extra unitary mirrors), let $s(S)$ be the number of reversed members minus the number of fixed members. With $m$ independent unitary mirror circles the answer for positive $c_A$ is the direct sum, **with $3^m$ copies for each subset**, of
$$
 \begin{array}{c|ccc|c}
 &K_r&K_i&K_P&K_{\rm intrinsic}\\ \hline
 S&D^s&D^{s-2}&D^{s-1}&D^{s-1}/\eta D^s .
 \end{array} \tag{3}
$$
Use the table entry from $D^s$ to $D^{s-1}$ on each real-line generator and zero on each imaginary-line generator.

For the subset splitting, restriction to the point $1$ on a circle is split by pullback. Removing that point gives a real line with trivial or reversed involution. Ordinary suspension shifts by $-1$, and reversed suspension by $+1$ by Real Bott periodicity (one of each has zero net shift). All twists pull back from the other factors. Thus the generators in (3) are the listed coefficient generators with those compactly supported suspensions, extended by zero as relative classes and pulled back in the unselected coordinates.

For an extra independent unitary mirror, cut its circle to an interval. At each end the mirror character is $+$ or $-$, and in the interior the stabilizer in that factor is trivial. In every degree the endpoint map to the underlying group is $(a,b,c,d)\mapsto a+b-c-d$. It is split surjective, so the restricted classes give precisely its kernel by the same interval argument. A generator $g$ before adding this circle gives the three independent generators
$$
 (g,0,g,0),\quad(-g,g,0,0),\quad(0,0,-g,g).
$$
All constructions commute with multiplication by $\eta$. This proves (3) without a possible hidden extension between strong and weak summands.

### 4. Examples

For square $+1$ in the two-dimensional magnetic reflection, the subset shifts in the order $\varnothing,x,y,xy$ are $0,1,-1,0$. Thus
$$
 K_r=\mathbb Z^2\oplus\mathbb Z/2,\quad
 K_i=(\mathbb Z/2)^3,\quad
 K_P=\mathbb Z\oplus(\mathbb Z/2)^3.
$$
Both integer generators reduce modulo two in their own summands, and the $y$ torsion maps identically. Only the integer $x$ winding is intrinsic.

For the three-dimensional magnetic twofold rotation of square $+1$, the shifts $1,0,-1,-2$ have multiplicities $1,3,3,1$. The groups in order are $\mathbb Z^3\oplus(\mathbb Z/2)^4$, $\mathbb Z\oplus(\mathbb Z/2)^4$, and $\mathbb Z\oplus(\mathbb Z/2)^6$. The three degree-zero parities and three degree-minus-one identities exhaust the point torsion. Again one integer survives.

For the magnetic glide (1) with fixed ordinary $y$, the two shifts are $0,-1$. One obtains
$$
 \mathbb Z^2\xrightarrow{f_r}\mathbb Z\oplus\mathbb Z/2,\qquad
 (a,b)\mapsto(0,b\bmod 2),\qquad f_i:\mathbb Z/2\to K_P\ \text{zero}.
$$
The winding-one path above, constant in $y$, is an explicit intrinsic generator. The additional torsion is extrinsic, even though the point group alone cannot tell this. Independent unitary mirrors give the noncyclic extensions of these examples by the three endpoint tuples above.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005462/)

[Official PC-005462](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/273.json) · [Posing paper](https://arxiv.org/pdf/2509.06879) · [Earlier complex-linear result #285](https://github.com/OpenRSI-Foundation/physics-commons/issues/285) · [Gap flattenings](https://arxiv.org/abs/1812.09133) · [Doran, Méndez-Diez and Rosenberg on Real sign choices](https://arxiv.org/pdf/1306.1779) · [Real Bott coefficients](https://math.berkeley.edu/~fengt/282C.pdf)

## Prior work on this problem

Titov, [Commons #285](https://github.com/OpenRSI-Foundation/physics-commons/issues/285), computes complex-linear cyclic groups with optional screw or glide. I treat antiunitary sewing and also noncyclic groups of independent mirrors. The opposite-sign circle groups themselves are classical, as in Doran, Méndez-Diez and Rosenberg. The calculation below identifies the two maps, including the integral extension and explicit endpoint generators, in the crystalline settings specified here.
