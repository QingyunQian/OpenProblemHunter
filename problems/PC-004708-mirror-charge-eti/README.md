# PC-4708 | An enriched ETI with a full torus classification

Here is a specified symmetry action and slab, including a limitation on what a stable class can predict about a raw open spectrum. Work at one reference energy. Write $D=H-E$. Take a symmorphic unitary mirror $R:x\mapsto-x$ and an onsite unitary charge $Q$, with

$$
Q^2=R^2=1,\quad RQ=-QR,\quad [Q,D(k)]=0,\quad
RD(k)R^{-1}=D(-k_x,k_y,k_z).
$$

The minus sign is central and the conjugation actions commute. For example take Pauli $Z,X$ on a doublet, with $X$ accompanied by spatial reflection. Use $z$-normal surfaces, translation along the surface, and require the termination to preserve both symmetries. Allow stabilization by trivial doublets and compact-in-the-normal-direction, continuous-in-momentum changes to surface couplings. Exponentially local models suffice and gapped homotopies may be approximated uniformly by finite Fourier series with symmetry projection.

## Group, images and forgetting

A constant basis identifies the two charge spaces by $R$. Exactly, including on the mirror planes,

$$
D=A(k)\oplus A(-k_x,k_y,k_z).
$$

The functor of taking the first block has a two-sided inverse at the level of maps, homotopies and stabilization. In particular there is no extra mirror-plane gluing parameter. Polar reduction of $A$ to $U$ leaves four independent integers

$$
(n_x,n_y,n_z,w),\quad n_j=\oint_j d\log\det U/(2\pi i),\qquad
w=\frac1{24\pi^2}\int_{T^3}\operatorname{tr}(U^{-1}dU)^3 .
$$

Indeed split off the determinant as one scalar, leaving a map to stable $SU$. Its first two homotopy groups vanish and its third is $\mathbb Z$, so on the three-complex only $H^3$ remains. The displayed form measures degree with orientation fixed below, and is additive since the cross term for products is exact.

For a gap along the imaginary axis, flatten the two spectral halves of $A$ to $\pm1$ by affine interpolation within each open half-plane using Riesz projectors. Jordan parts cause no crossing. In $P_+-P_-$ rotate the minus coefficient on a semicircle to $+1$, preserving invertibility. Multiply first by a constant phase for the other line gap. Mirror the whole path on the second block. Both line-gap images vanish, so **all four integers are intrinsic** under the specified actions. Forgetting both symmetries sends the tuple to $(0,2n_y,2n_z,0)$, by orientation reversal. In particular $(0,0,0,1)$ becomes completely trivial.

## Exact test for a surface gap

Choose the Toeplitz convention $e^{ik_z}\mapsto S$, the unilateral forward shift. For each surface momentum the compression $T_A$ is Fredholm, since $T_{A^{-1}}$ is an inverse modulo compact operators (check on Laurent polynomials and pass to the norm limit). Its family index has

$$
(\operatorname{rank},c_1)[\operatorname{Ind}T_A]=(-n_z,-w)
\quad\text{on }T^2.
$$

Here $c_1(P)=\int\operatorname{tr}P\,dP\wedge dP/(2\pi i)$. To verify the formula it suffices to test the scalar generators and a strong generator. The in-plane scalars are invertible on the half-space. $S$ misses one site. Take a smooth rank-one projection $P(x,y)$ with $c_1=1$, for example pull back a Hopf line by a degree-one torus-to-sphere map, choosing orientation accordingly. With $t=e^{ik_z}$ set

$$
A_*=(1-P+tP)\oplus t^{-1}.
$$

It has zero determinant windings. In the first block the $z$ component of $U^{-1}dU$ is $iP\,dk_z$, and the two off-diagonal terms are $(t-1)(1-P)dP$ and $(1-t^{-1})P dP$. The cubic trace integrates with factor $3i\int(2\cos k_z-2)\,dk_z=-12\pi i$, giving $w=1$. Its cokernel is the line $P$ at site zero, its kernel the constant line there. This proves the formula by additivity. The partner has invariants $(-n_z,+w)$ at this surface. The opposite face reverses the index.

These two integers are **complete** obstructions to making the surface family invertible by the allowed perturbations. Necessity follows from index invariance. For sufficiency take a common finite-dimensional target subspace $V$ making the map onto the quotient by $V$ surjective. It exists by compactness of $T^2$ and the openness of surjectivity. Its kernel bundle $K$ has class $[K]-[V]=\operatorname{Ind}$. At zero index the bundles are isomorphic after stabilization (or use rank and first Chern class on a two-complex). Replace the component into $V$ on $K$ by an isomorphism, leaving the complement mapped isomorphically onto the quotient. This finite-rank correction may be approximated uniformly by finitely supported surface layers and trigonometric polynomials since invertibility is open on a compact base. Reflect the correction to the partner.

## Spectral content and the open-bulk qualification

* The essential gap in the sense of invertibility modulo compact operators always survives. In the stronger sense of excluding an extensive normal skin obstruction, $n_z\ne0$ forces a kernel or cokernel at **every** surface momentum, persisting in a neighborhood of $E$ by continuity. The two sectors cannot mix. There is no generic isolated-ETI interpretation there.
* At $n_z=0$ there is a representative without such filling. If $w\ne0$, a fully gapped surface is impossible. In the generator, couple the defect domain line into the missing target by a section of $P$ at layer zero. The operator is invertible precisely off its zeros. A transverse section gives isolated surface defects with total signed vorticity $+1$. For the general index-zero-rank case use the finite reduction $K\to V$ above. The determinant is a section of $\det V\otimes(\det K)^*$ of Chern number $w$, giving the same count for transverse defects. Reflection reverses it in the other charge. These are zeros of the reduced inverse problem at the reference point. Topology alone does not prescribe Jordan order, arc shape or a particular exceptional degeneracy. With $w=0$ both in-plane integers leave this face gappable. They can matter on cutting a different direction. No additional hinge-only obstruction on this slab follows from this action.
* If gap retention means a statement about the eigenvalues of **every finite open truncation** in the thermodynamic limit, the requested assignment by class is impossible. Already $A=\operatorname{diag}(t,t^{-1})$ and $I_2$ have identical zero tuples. At every thickness the first unmodified compression is nilpotent with all eigenvalues zero, the second has all eigenvalues one. The example can be added to any class. The half-space obstruction is robust, whereas accidental filling must be checked for the termination. The two notions of gap cannot be exchanged in this question.

For ordinary class A remove the partner and the symmetry requirement at the start. The same computation gives the ordinary nonzero $w_3$ surface obstruction when $n_z=0$ and the open bulk stays gapped. In the enriched problem the two opposite defects cannot annihilate because every allowed boundary operator is charge diagonal.

Background on [ETIs](https://arxiv.org/abs/2008.01090), [open versus periodic bulk topology](https://arxiv.org/abs/2205.15635), [order-two spatial symmetry](https://arxiv.org/abs/2411.03410) and [line-gap images](https://arxiv.org/abs/2509.06879). The calculation specializes to the projective charge–mirror pair above.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
