# Switching the first echo with a one-site reflector

**Qingyun Qian · [PC-4565](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4565)**

## 1. Result and circuit

Time below is in two-layer periods. Use $L\ge2$ sites numbered $0,\ldots,L-1$. The first layer pairs $(0,1),(2,3),\ldots$ and the second pairs $(1,2),(3,4),\ldots$. Apply a one-site unitary to every unpaired end in its idle layer. There is no bond between the ends, ancillary register or external drive depending on the length.

Use the field $K=\mathbb F_{13}$ for **basis labels**, ordinary complex numbers for amplitudes, and $\omega=\exp(2\pi i/13)$. Take $a=4$, $b=-2$, $\Delta=a^2-b^2=-1$ in $K$. The same bulk gate acts on every bond, in left-to-right order,

$$
G|x,y\rangle=\omega^{f(x,y)}|ax+by,bx+ay\rangle,\qquad f(x,y)=x^2y .
$$

The gates on the left and right are respectively

$$
R_0|x\rangle=\omega^{x^3}|2x\rangle,\qquad
R_\sigma|x\rangle=\omega^{2x^3}|(a+\sigma b)x\rangle,\qquad \sigma\in\{+1,-1\}.
$$

Thus the right multiplier is 2 or 6. Denote the period by $U$ and the normalized trace by $\tau$. The following statements hold.

1. The bulk is entangling, dual-unitary and non-Clifford. On the infinite chain any two fixed finite traceless probes have zero correlation at all sufficiently late times, uniformly over relative translations.
2. For **every** length and time, including arbitrarily many reflections, $\tau(U^{-t}A U^t B)$ for arbitrary fixed-size local operators reduces to a bounded number of quadratic Gauss sums in $L$ variables. The number of field operations is polynomial in $L$ and $\log(2+t)$. We give the local space and time contractions, a signed reflected propagation formula and the trace including its phase.
3. For $L=13^s$, $s\ge1$, put

$$
T_- = L,\qquad T_+=3L.
$$

For **all** traceless $A,B$ on site 0 the correlation vanishes for $0<t<T_\sigma$. At $t=T_\sigma$ every single-site diagonal observable $D(x)$ is taken to $D(-x)$ at its original site. In particular $Z|x\rangle=\omega^x|x\rangle$ has $\tau(U^{-T_\sigma} Z_0 U^{T_\sigma} Z_0)=1$. The Hermitian probe $(Z_0+Z_0^\dagger)/\sqrt2$ has the same unit return. The least positive full period, even up to global phase, is $2T_\sigma$.

The switch in the third statement is exact even for arbitrary local phases $u$ satisfying $u(-\mathbf x)=\overline{u(\mathbf x)}$, fixed from period to period. It does not require a Clifford circuit. The polynomial algorithm in statement 2 uses phases of degree at most three over $K$. An extra half layer can be included in the contraction. Return times are asserted stroboscopically.

## 2. Local cancellations and the bulk

Write $u=ax+by$, $v=bx+ay$. The input pair determines the output pair bijectively by $\Delta\ne0$. Across space the same vertex is the monomial unitary

$$
 (x,u)\longmapsto (y,v)
 =\left((u-ax)/b,\ (au-\Delta x)/b\right)
$$

with the same phase. Its linear part has determinant $-1$. The remaining pairing is bijective too, by $a\ne0$. Thus the gate is a perfect tensor in the two-to-two convention. In the folded circuit a traced pair of outgoing wires gives identity on the incoming wires, in either the time or the space orientation. For example,

$$
\sum_{y,v} G^{uv}_{xy}\overline{G^{u'v}_{x'y}}=\delta_{x,x'}\delta_{u,u'} .
$$

For a doubled wire with ket label $w$ and bra label $w+d$, the two copies obey the same linear rule separately on $w$ and $d$, in either orientation. Their relative phase is a finite difference of the phase polynomial. Where both incoming differences vanish the phases cancel. A traced unmatched wire has zero difference. At a reflector both labels simply acquire the same multiplier, and the phase difference is again local. These rules permit elimination without summing over a new boundary history. Section 3 solves the reflected difference network. Section 4 performs the remaining contraction even when two paths have nonzero differences throughout the chain.

The gate sends $13^{-1/2}\sum_x|x,0\rangle$ to a maximally entangled vector. Conjugating a first-input shift by the gate gives a displacement decorated by the quadratic difference $(2x+1)y$ in invertibly changed coordinates. This cannot be a Weyl operator. In particular the Clifford simulation rule alone does not apply.

For a stronger mixing check than the one-site depolarizing edge channels, encode each pair of adjacent sites of the infinite chain as a cell. With $z$ a cell translation, the period on compact label vectors is a Laurent matrix

$$
F(z)=
\begin{pmatrix}a&bz^{-1}\\bz&a\end{pmatrix}
\begin{pmatrix}a&b\\b&a\end{pmatrix},\qquad
\operatorname{tr} F=2a^2+b^2(z+z^{-1}),\quad\det F=\Delta^2 .
$$

No nonzero compact column can return up to translation after $k>0$ periods. Otherwise $F^k$ has an eigenvalue $z^m$ over an algebraic closure of $K(z)$, so one eigenvalue of $F$ is $c z^{m/k}$ for a constant root of unity $c$. Its sum with $\Delta^2 c^{-1} z^{-m/k}$ cannot have the three distinct nonzero monomials displayed above. This argument works in characteristic 13 even when $13\mid k$. It applies equally to rows (with the reversed translation convention if needed).

Consequently the width of any fixed nonzero finite label under iteration tends to infinity. Infinitely many visits to bounded width would repeat a pattern modulo cell translations by finiteness of the field. Expand each probe in shifts times diagonal characters. A nonzero initial shift has to propagate into the final probe's support or the trace vanishes. With zero shift on both probes, phases cancel and a nonconstant final character pulled back as a row has to fit into the initial support. Both possibilities eventually fail. Only identity components survive. Either sublattice and a final half layer are covered by taking the finitely many translated cell representatives and absorbing a half layer into a probe. This infinite-chain argument can be made entirely in finite light cones.

## 3. Eliminating the two reflecting ends

Let $S_0,S_1$ be the swaps of labels on the bonds of the respective layers, with fixed points on unpaired sites. Give a left fixed point sign $+1$ and a right fixed point sign $\sigma$. These are involutions. On a column of labels or of doubled-wire differences, set

$$
A_j=aI+bS_j,\qquad F=A_1 A_0,\qquad P=S_1 S_0 .
$$

The one-site gates give exactly the specified fixed-point entries of $A_j$. The auxiliary signed permutation $P$ runs through the even sites in increasing order, then the odd sites in decreasing order, returning to 0. It picks up $\sigma$ once on each full tour. In particular $P^L=\sigma I$. This is the unfolded path of the swap part, **not** the physical evolution $F$.

Combining forward and backward local elimination gives a scalar wave recurrence on this path. In fact $\Delta A_j^{-1}=aI-bS_j$, so the single-swap terms cancel and

$$
H:=F+\Delta^2 F^{-1}=2a^2 I+b^2(P+P^{-1}).
\tag{1}
$$

Thus for $D_0=0$, $D_1=1$, $D_{t+1}(h)=hD_t(h)-\Delta^2D_{t-1}(h)$ we obtain, for $t\ge1$,

$$
F^t=D_t(H)F-\Delta^2 D_{t-1}(H)I .
\tag{2}
$$

The two scalar coefficients can be evaluated by powering a two-by-two matrix in $K[z,z^{-1}]/(z^L-\sigma)$ with $h=2a^2+b^2(z+z^{-1})$. Evaluation at $P$ folds **all** reflected images with their signs. This calculation costs $O(L^2\log(2+t))$ field operations with elementary polynomial multiplication for the two coefficient lists. The sign at the far end is imposed locally in (1). Dropping it would give the wrong first return.

## 4. The full quantum two-point function

Write $U^t|x\rangle=\omega^{\Phi_t(x)}|F^tx\rangle$. The polynomial $\Phi_1$ is the sum of the first-layer phases on $x$ and the second-layer phases on $A_0x$. Repeated squaring uses

$$
\Phi_{s+t}(x)=\Phi_s(x)+\Phi_t(F^s x).
$$

A degree-three polynomial in $L$ variables has $O(L^3)$ coefficients. Direct substitution costs at most $O(L^6)$ field operations per composition. This is one simple bound for binary time, with no factor exponential in the number of reflections. Inverse steps use $-\Phi_1(F^{-1}x)$.

Let $W(d,m)|x\rangle=\omega^{m^T x}|x+d\rangle$, and take $A=W(e,n)$, $B=W(d,m)$. The doubled histories start a displacement $d$ apart. The contraction in Section 2 leaves a final closure constraint and a single background vector,

$$
\boxed{
\tau(U^{-t}A U^t B)=
{\bf1}_{F^t d+e=0}\,13^{-L}\!
 \sum_{x\in K^L}\omega^{
 m^T x+n^T F^t(x+d)+\Phi_t(x+d)-\Phi_t(x)} .}
\tag{3}
$$

Indeed the forward branch starting at $x+d$ ends at $F^t(x+d)$, and the insertion of $A$ must bring this back to $F^tx$. All other wire labels have been eliminated. Equation (2) computes the difference and character tests. Equation (3) includes the phase from applying the final character **before** its shift. For any fixed probe support the number of terms of this type in its Weyl expansion is bounded independently of $L,t$.

The exponent is at most quadratic. Diagonalize its quadratic form by congruence over $K$, using the sum of two basis vectors if only an off-diagonal pivot is present. A surviving linear character in the null space gives zero. Otherwise completing squares leaves a constant $c$ and $r$ nonzero squares with coefficients $q_i$. The value after closure is

$$
\omega^c 13^{-r}\prod_{i=1}^r
 \left(\sum_{u\in K}\omega^{q_i u^2}\right).
$$

This is exact small cyclotomic arithmetic. There is no need to choose a square-root phase. More generally a fixed ordered product of Heisenberg Weyl insertions acts as a translation times a quadratic phase, since each conjugated shift has this form and translations preserve degree. Its trace has the same reduction.

## 5. Why this is the first echo

Both $e_0$ and $e_0^T$ are cyclic for $F$ acting on their respective sides. To see this, their spans under nonnegative powers are also invariant under $F^{-1}$ by invertibility and finite dimension. They are therefore invariant under $P+P^{-1}$ by (1). The row $e_0^T F=2e_0^T A_0$ supplies the neighbor $e_1^T$ and the column $F^{-1}e_0=2^{-1}A_0^{-1}e_0$ supplies $e_1$. The sites 0 and 1 are neighbors on the unfolded cycle. Two adjacent vectors generate it by applying $P+P^{-1}$ and subtracting the already known neighbor, including its sign. For $L=2$ the first two vectors already suffice.

If $F^t$ returns either endpoint-0 vector to a scalar multiple of itself, commuting with $F$ and using cyclicity gives $F^t=cI$. Hence for non-scalar $F^t$ all traceless endpoint autocorrelations vanish. A nonzero endpoint shift fails closure in (3), while two diagonal probes require a row return by character orthogonality. This argument uses no restriction on the phases. Conversely a scalar $F^t$ always gives a diagonal signal for a suitable pair of probes.

Now take $L=13^s$, $s\ge1$. The signed cycle has minimal polynomial $z^L-\sigma=(z-\sigma)^L$ because the orbit of $e_0$ is a basis. For $h_\sigma=2a^2+2\sigma b^2$ we have

$$
H-h_\sigma I=b^2 P^{-1}(P-\sigma I)^2 .
\tag{4}
$$

Thus $H-h_\sigma I$ is nilpotent with Jordan block sizes $(L+1)/2$ and $(L-1)/2$. Equivalently the nullity of its $j$-th power is $\min(2j,L)$. In particular its first nullity is two.

* **Right multiplier 6.** Here $h_-=2\Delta$ and $H-h_- I=F^{-1}(F-\Delta I)^2$. The only eigenvalue of $F$ is $\Delta=-1$. Cyclicity makes it a single block of size $L$. The first positive scalar power is $L$, giving $-I$.
* **Right multiplier 2.** Here $F(H-h_+ I)=(F-4I)(F-10I)$, since $(a+b)^2=4$ and $(a-b)^2=10$ in $K$. By cyclicity there is at most one block per eigenvalue. The nullity two in (4) forces both eigenvalues to occur, and the largest block has size at least $\lceil L/2\rceil$. The ratio $4/10=3$ has order three. The first positive scalar power is $3L$, again giving $-I$ since $4^3=10^3=-1$ and $L$ is odd.

For clarity, on a nonzero-eigenvalue block of size $m$, writing $t=13^j u$ with $13\nmid u$ kills the nilpotent part precisely if $13^j\ge m$. Indeed Frobenius raises the nilpotent to power $13^j$, and the linear coefficient in the remaining binomial with exponent $u$ is nonzero. In both cases the largest block is larger than $L/13$ and at most $L$.

At the first scalar time $T_\sigma$ every basis label is negated. The phases cancel from all diagonal probes, so the asserted signal is exact. For odd phases the second traversal of this **entire** time interval has conjugate phase at every gate, since every intermediate label is the negative of its first-traversal value. This gives $U^{2T_\sigma}=I$. No earlier projective return is possible, since scalar times for $F$ are multiples of $T_\sigma$ and negation is not the identity. This proves the sharp claim.

## 6. Scope and sources

This is an existence result for engineered reflectors in a mixing family. It uses additional monomial structure alongside dual unitarity. It does not assert generic solvability, a constant bond dimension for the contracted network, or a linear revival time for every length.

- [Bertini, Claeys and Prosen](https://arxiv.org/abs/2505.11489), conclusion on finite-volume correlations and boundaries. [Tan](https://arxiv.org/abs/2603.19363) treats periodic semi-ergodic dynamics.
- [Borsi and Pozsgay](https://arxiv.org/abs/2201.07768) study perfect permutation gates and finite-field recurrences for periodic systems. The reflected circuit here uses an end sign and a signed cycle, with no physical wrap-around bond.
- For the related **bulk** question PC-3654 see [#279](https://github.com/OpenRSI-Foundation/physics-commons/issues/279), [#386](https://github.com/OpenRSI-Foundation/physics-commons/issues/386) and [#722](https://github.com/OpenRSI-Foundation/physics-commons/issues/722). The finite-field contraction ideas have precedents there. The distinct result here is the boundary law (1)–(4), including exact first endpoint signals, their switch by one distant gate and the full quantum periods.
