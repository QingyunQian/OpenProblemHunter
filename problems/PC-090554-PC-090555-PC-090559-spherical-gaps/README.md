# Quantitative bounds for three clustered spherical parents

We study the positive gap at fixed flux. All estimates use the undecorated sphere and the actual sum over unordered clusters. They leave the thermodynamic gap questions open.

Write $`F=N_\phi`$, $D=F+1$, $S=F/2$ and $q=k+1$. Take $N=kb$ with $b\ge2$ and $`F=r(b-1)`$. We treat these three cases in one argument.

|Problem|$`(q,r)`$|penalized spins|
|---|---|---|
|[PC-90554](https://github.com/OpenRSI-Foundation/physics-commons/issues/4113)|$`(3,2)`$|$qS$|
|[PC-90555](https://github.com/OpenRSI-Foundation/physics-commons/issues/4114)|$`(4,2)`$|$qS$|
|[PC-90559](https://github.com/OpenRSI-Foundation/physics-commons/issues/4119)|$`(3,3)`$|$qS,qS-2$|

Write $`H_m`$ for the Hamiltonian on $m$ particles **at this same flux**, $`Z_m=\ker H_m`$, $`z_m=\dim Z_m`$, and $`\lambda_i`$ for the eigenvalues of $`H_N`$ with multiplicity starting at one. We prove

$$
z_N=1,\qquad
\Delta_N=\lambda_2\ \ge\
\frac{10^{-12NF^2}}{16D^{N+q}(1+qF^2)^2}.
\tag{1}
$$

For the two contact parents we also obtain

$$
\lambda_{z_{N-1}}\le q\,\frac{qF+1}{F+1},\qquad
z_{N-1}=\binom{b+1}{2}.
\tag{2}
$$

For **all three** there is a constant independent of flux such that

$$
\lambda_{z_{N-j}}\le C j,\qquad 1\le j\le N.
\tag{3}
$$

Here $`z_{N-1}\ge D`$ even for the Gaffnian. Thus the estimate controls a whole subspace of neutral excitations. Section 5 gives a separate explicit constant and trial state for the Gaffnian.

The bounds serve different purposes. Equation (1) excludes collapse faster than $`\exp(-O(N^3))`$. Equation (3) is a variational bound on low levels. Neither gives a constant lower bound or a decaying upper bound.

## 1. Cluster equations and the root

Use orthonormal magnetic orbitals $0,\ldots,F$. A symmetric state has ordered coefficients $`c_{\boldsymbol i}`$ invariant under permutations, with norm squared $`\sum_{\boldsymbol i}|c_{\boldsymbol i}|^2`$. Fix the last $N-q$ spectator slots. For the first $q$ slots fix $`m=\sum i_l`$ and put

$$
B_i=\prod_l\binom F{i_l},\qquad W_i=\sum_l i_l^2.
$$

On this slice the forbidden subspace in symmetric tensors is spanned by $`\sqrt{B_i}`$ for contact, and by $`\sqrt{B_i}`$ and $`W_i\sqrt{B_i}`$ for the Gaffnian.

For clarity, lowering the top vector in the product spin representation gives the first formula by the binomial theorem. For three bosons the symmetric weight space at index sum two has dimension two, at sum one dimension one. Its direction orthogonal to the lowered top spin at sum two is therefore a highest weight of spin $3S-2$. In coordinates divided by $\sqrt B$ it is an affine function with nonzero slope of the indicator that both indices are in the same slot. Lowering to sum $m$ averages this function over a uniformly chosen pair of the $m$ lowered spin-half positions. Indeed each spin $S$ is the symmetric tensor of $F$ spin halves, and all orders of lowering distinct positions have the same coefficient. The probability of a common slot is $`(W_i-m)/(m(m-1))`$. This gives the asserted span for $2\le m\le3F-2$. The other slices have dimension one.

Call a sorted cluster a pivot when its spread is less than $r$. At fixed sum the contact pivot is the unique balanced tuple. For triples with $r=3$ there are at most two pivots. Besides the balanced one they are, according as $m=3t,3t+1,3t+2$,

$$
(t-1,t,t+1),\quad(t-1,t+1,t+1),\quad(t,t,t+2)
$$

when in range. Their $W$ is two above the minimum, and all nonpivots are strictly higher (smoothing a spread of at least three drops $W$ by at least four). Their $B$ is at least one quarter of the maximum by adjacent binomial ratios. At the balanced tuple $B$ is maximal by log concavity.

A sorted $`N`$-tuple without a pivot obeys $`i_{a+k}\ge i_a+r`$. Since $`F=r(b-1)`$, each of the $k$ subsequences of length $b$ must run through $0,r,\ldots,F$. This leaves just the root. The cluster equations solve every pivot coefficient from larger $W$ with the same spectators. With two pivots use linear interpolation in $W$ to isolate either one. This proves $`z_N\le1`$.

For existence one may work in the polynomial chart, with monomials weighted by the square roots of the binomials. Symmetrize a product of squared Vandermondes on $k$ groups of $b$ variables each. For $r=3$ there are two groups. Multiply before symmetrizing by the product of all cross differences oriented from the first group to the second except a fixed perfect matching. Each variable has degree at most $F$. Vanishing on a $`q`$-fold diagonal has order at least two for contact and at least three in the latter construction, since a split of three as two plus one keeps at least one cross factor. This kills the stated cluster rows by evaluation and, for the second row, application of $`\sum_l(x_l\partial_{x_l})^2`$ before evaluation. At $b$ distinct points each repeated $k$ times the surviving terms distribute all points to each group. In the matched construction equal points must be matched and the product of the remaining oriented differences is independent of the assignment. Hence the symmetrization is nonzero.

## 2. Controlling the elimination error

Let $\psi$ be a unit vector perpendicular to $`Z_N`$ and let $`E=\langle H_N\rangle_\psi`$. Subtract a multiple of the nonzero ground state to make the root coefficient vanish. This is possible by the triangular equations. The new vector has norm at least one and the same energy. Let $c$ now denote its coefficients. Choose an ordered tuple maximizing

$$
|c_{\boldsymbol i}|R^{W_{\boldsymbol i}},\qquad R=10^6.
$$

It contains a pivot, which we put first. Write $p$ for this pivot. Test the cluster against the vector with entries

$$
\sqrt{B_i/B_p}\,L(W_i),
$$

where $L=1$ for a single pivot and otherwise $`L(W_p)=1`$ and $L$ vanishes at the other pivot, with degree one. Its norm is at most $`2D^{q/2}(1+qF^2)`$. Since it belongs to the forbidden span, the absolute pairing at these spectators is at most this norm times $\sqrt E$.

All permutations of the chosen pivot contribute with the same phase. A nonpivot with $`W_i-W_p=h\ge1`$ contributes at most $`2(1+h)R^{-h}|c_{\boldsymbol i}|`$ where the rightmost coefficient is the maximizing one. There are at most $`625(1+h)^2`$ ordered tuples at this increment. Indeed $`\sum_l(i_l-m/q)^2`$ is at most $h+4$ since the pivot has spread at most two and $q\le4$. Each coordinate admits at most $2\sqrt{h+4}+1\le5\sqrt{h+1}$ choices. Thus even allowing an extra factor $4!$ the total relative tail is bounded by

$$
30000\sum_{h\ge1}(1+h)^3R^{-h}\le 30000\cdot8/(R-8)<1/2.
$$

Consequently the maximizing coefficient has modulus at most $`4D^{q/2}(1+qF^2)\sqrt E`$. Every coefficient is at most $R^{NF^2}$ times that bound. Summing squares over at most $D^N$ tuples proves (1).

## 3. Explicit contact band

Let $`u_z`$ be a unit spin coherent orbital at $z$ on the sphere with uniform probability measure $dz$. Resolution of the identity on the highest spin gives, for $`a_z=a(u_z)`$,

$$
H^{(0)}_m=\frac{qF+1}{q!}\int (a_z^\dagger)^q a_z^q\,dz.
$$

The factorial converts ordered choices to subsets. On the kernel of this term the occupation of any one coherent mode is at most $q-1$, since $`a_z^q`$ annihilates every zero mode by continuity. For any unit orbital $g$ and any unit $`\phi\in Z_{N-1}`$, the trial vector $`a^\dagger(g)\phi`$ has norm at least one. Its energy before normalization is

$$
\frac{qF+1}{q!}\,q^2\int|\langle u_z,g\rangle|^2
\|a_z^{q-1}\phi\|^2\,dz
\le q\frac{qF+1}{D}.
$$

Here the commutator contributes $q^2$, and $`(q-1)!/q!=1/q`$. Creation is injective and the estimate holds throughout its image.

To count this space for contact use the familiar admissible configurations. Here are details to avoid relying on any counting asymptotic. For $N-1$ particles the preceding triangular upper bound applies unchanged. The first $k-1$ residue subsequences of a sorted admissible tuple are forced to occupy the full even sequence. The last has length $b-1$ and each entry can be even or odd between its neighbors. In fact its $`j`$th entry, starting at zero, lies between $2j$ and $2j+2$ and its offsets are nondecreasing. Thus there are $\binom{b+1}{2}$ choices independent of $k$. For each tuple form a product of squared Vandermondes over its residue subsequences, multiplying the shorter group's Vandermonde square by the monomial symmetric function with these offsets, and symmetrize over all particles. The largest sorted exponent list in descending lexicographic order is the given admissible tuple with nonzero coefficient. This follows by the leading term rule on each group and merging the sorted lists, since a decrease of one sorted list lowers the merged list. All equal leading terms add. The polynomials belong to the kernel by diagonal vanishing. This proves the count.

## 4. Inserting many particles without concentrating their density

We prove (3). Constants below depend only on $q,r$. The key point is that multiplication of the **whole** zero-mode space by one fixed power of a creation operator has a controlled Rayleigh quotient, even when the added particle number grows with the flux.

**A delocalized orbital.** Choose a maximal family of directions at geodesic separation at least $F^{-1/2}$ on the unit sphere. Covering by caps and packing caps of half the radius give $`\Theta(F)`$ points and at most $`O((l+1)^2)`$ within distance $`(l+1)F^{-1/2}`$ of any direction. Choose signs on their unit coherent vectors so that the squared norm of the sum is at least their number. Independent signs give this value in expectation. Normalize the sum to $g$. Since the modulus of the coherent overlap at angle $\theta$ is $`\cos^F(\theta/2)\le e^{-F\theta^2/8}`$, summation over annuli gives

$$
\sup_z|\langle u_z,g\rangle|\le C D^{-1/2}.
$$

In the frame at $z$ write $`u_{z,t}`$ for the rotated magnetic orbital $t$ steps below the top, $0\le t\le2$. The same estimate holds for these orbitals. Indeed the coherent states at chart coordinate $e^{i\theta}/\sqrt F$ in this frame have coefficients

$$
d_t e^{it\theta},\quad d_t=\sqrt{\binom Ft F^{-t}}(1+1/F)^{-F/2}.
$$

Fourier extraction represents $`u_{z,t}`$ as a weighted average of these coherent vectors with absolute mass $`1/d_t\le4`$ for $F\ge2$. Frame phases are immaterial.

**Control of short annihilation products.** For a unit state $\xi$ denote by $`e_0`$ its top-spin contact energy. For $`0\le l<q`$, write $`A_l(z)`$ for any product of $l$ annihilators from the first three rotated orbitals. Then

$$
\int\|A_l(z)\xi\|^2\,dz\le C(1+e_0/D)^{l/q}.\tag{4}
$$

Here and below the integral may equivalently run over Haar frames, as the norms are unchanged by rotations around the frame axis. To see (4), take the probability density $`\pi^{-D}|\langle \alpha|\xi\rangle|^2`$ on complex amplitude space, using normalized oscillator coherent states $`|\alpha\rangle`$. The expectation of a product of squared linear amplitudes is the norm squared of the corresponding product of **creators** acting on $\xi$. This follows by integrating the monomials of the number basis against the complex Gaussian. For orthogonal modes with multiplicities the rising occupation factors dominate the falling ones. The expected $`2q`$-th power for a single spin coherent orbital is the expectation of $`(n+1)\cdots(n+q)`$ in that mode. It is bounded by $`C(1+\langle(n)_q\rangle)`$ with falling factorial $`(n)_q`$. Its spherical average is at most $`C(1+e_0/D)`$ by the contact formula. The same bound holds in each rotated mode $t\le2$ by the Fourier extraction, Jensen and Haar invariance. Hölder on the joint amplitude and frame probability space now proves (4).

**Induction.** Besides the top-spin term, the Gaffnian has the spin $qS-2$ projector. The corresponding energy is

$$
\frac{qF-3}{q!}\int\|A(z)\xi\|^2\,dz,
$$

where $A$ is the contraction of the $q$ annihilators with a unit highest-weight tensor in the rotated frame at index sum two. This is the resolution of the identity in that irrep, with the same ordered-slot convention as before. Both terms thus involve only boundedly many monomials and modes $t\le2$.

Fix any unit $`\phi\in Z_{N-j}`$. Put $`B=a^\dagger(g)`$, $`b_i=\|B^i\phi\|`$, $`\psi_i=B^i\phi/b_i`$, $`E_i=\langle H_{N-j+i}\rangle_{\psi_i}`$. Then $`E_0=0`$. For $s\le i$, number-basis expansion in $g$ gives $`b_i^2/b_{i-s}^2\ge(i)_s`$. Let $A$ be a forbidden cluster contraction and let $`\partial A=[A,B]`$. The commuting rule

$$
0=B^i A\phi=\sum_{s=0}^{\min(i,q)}(-1)^s\binom is(\partial^s A) B^{i-s}\phi
$$

holds at each frame. Every resulting term for $s\ge1$ has $s$ overlaps bounded by $C/\sqrt D$ and a product of $q-s$ annihilators. Moving the $s=0$ term left, squaring, integrating and applying (4) yields

$$
E_i\le C_0 D\sum_{s=1}^{\min(i,q)}(i/D)^s(1+E_{i-s}/D)^{1-s/q}.
$$

Since $i/D\le N/D\le3$, the induction hypothesis $`E_h\le K h`$ for $`h<i`$ makes the right side at most $`C_1 i(1+3K)^{1-1/q}`$. Choose $K$ large enough that this is at most $Ki$. Creation is injective. The min-max principle applied to $`B^j Z_{N-j}`$ proves (3).

## 5. An explicit Gaffnian trial and constant

For the Gaffnian let $\Omega$ be the normalized ground state. Its uniqueness and rotation symmetry make it a singlet. Its one-body density matrix is $`(N/D)I`$ by irreducibility. Therefore the $D$ vectors $`a_i\Omega`$ are independent in $`Z_{N-1}`$, since particle annihilation commutes with every cluster annihilation. Fix any unit $g$. The space of $`a^\dagger(g)a_i\Omega`$ has dimension $D$. A specific unit trial is

$$
\frac{a^\dagger(g)a(h)\Omega}{\|a^\dagger(g)a(h)\Omega\|},\qquad \|h\|=1,\quad h\perp g.
$$

Its overlap with the ground state vanishes by the scalar one-body density.

For any unit $`\phi\in Z_{N-1}`$ the spin-zero-relative-angular-momentum part of the unnormalized trial $`a^\dagger(g)\phi`$ costs at most $`3(3F+1)/D`$ by Section 3. For the second part write its unit highest-weight tensor as $`v_{abc}`$ over ordered indices summing to two. With $`a_t`$ denoting annihilation in $`u_{z,t}`$ the rotated contraction gives

$$
A(z)a^\dagger(g)\phi=3\sum_{a+b+c=2}\overline{v_{abc}}\langle u_{z,a},g\rangle a_b a_c\phi.
$$

On every zero-mode sector each coherent annihilator has norm at most $\sqrt 2$ and maps into the next zero-mode sector. Fourier extraction in Section 4 sharpens the factor four to three here since $F\ge3$, $\binom F2/F^2\ge1/3$ and $`(1+1/F)^F\le e`$. Thus $`\|a_ba_c\phi\|\le 2\cdot 3^{\mathbf1_{b>0}+\mathbf1_{c>0}}`$. Cauchy–Schwarz against the unit tensor and $`\int|\langle u_{z,a},g\rangle|^2dz=1/D`$ give

$$
\lambda_D\le 3(3F+1)/D+
\frac{3F-3}{6}\frac{36}{D}(1+4\cdot9+81)<2133.
$$

The sum counts one term with $b=c=0$, four with exactly one positive index among $b,c$, and one with two. The constant is deliberately coarse. Obtaining any positive decay exponent remains open.

## Verification and scope

Run `python3 check.py` with Python 3.10 or later. It checks pivot separation and binomial ratios for all fluxes from $r$ through 40, and compares rational elimination with admissible counts on the two smallest sizes for each parent and up to two particles removed. In the rank test each sorted column is rescaled by its multinomial multiplicity and orbital weights. Counting subsets of labelled positions gives the row coefficients up to factors depending only on the spectators and this column. These finite checks supplement the proofs.

Run `python3 extra.py` for an independent check of the two forbidden spin slices via total spin squared for every flux from 3 to 30.

The spherical clustering and quasihole counting background is due to [Read and Rezayi](https://arxiv.org/abs/cond-mat/9809384) and [Read](https://arxiv.org/abs/cond-mat/0601678). See the linked proposals for the parent definitions. [Scheer and Khalaf](https://arxiv.org/abs/2610.18854v2) study a different Laughlin gap by a hierarchy of bounds. [Lemm, Nachtergaele, Warzel and Young](https://arxiv.org/abs/2507.18814) develop spectral comparisons across particle sectors. Here the spatially delocalized creation power, the quantitative pivot estimate and their applications are proved directly. All three applications share this manuscript and verification, and should be evaluated as related results.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms. The trajectory contains time-stamped remote commands and results selected for this problem, including development and verification. Unrelated work and session metadata are omitted.
