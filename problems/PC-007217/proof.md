# Three spatial line types and a frame parity invisible to the chiral winding

The crossing theorem below uses transverse sampling of the codimension-three stratum. Loop obstructions apply to changes of beams without assuming that every amplitude homotopy can be physically realized.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9783#issuecomment-8113213734) identified the generic crossing and suggested the transverse matrix description. The proof below gives its smooth reduction, oriented charge balance and persistence.

Fix a laboratory frame and write the real curve as $\mathrm{Re}(a e^{it}+b e^{2it})$, $a=u+iv$, $b=p+iq$. A dynamical spatial symmetry is an orthogonal transformation taking the curve to itself up to a time shift. We also give a test allowing time reversal. Let
$$
 A=a\cdot a,\qquad N=u\times v,\qquad B=\bar b\cdot N,\qquad h=2i A B .
$$
These follow directly from the correlation in the problem. Neither factor is defined by dividing by the other. This matters at a linearly polarized fundamental.

## Regular strata of the zero set

In the 12-real-dimensional amplitude space the generic zero strata are the following. Each imposes two real conditions.

* **Circular fundamental.** $A=0$, $a\ne0$, $B\ne0$. This imposes equal lengths and orthogonality on $u,v$. The differential of $A$ is surjective since $2a\cdot\delta a$ ranges over the complex plane. Typically the full trajectory is three-dimensional and has **no** improper spatial symmetry up to time shift.
* **Planar trajectory with rank-two fundamental.** $N\ne0$, $A\ne0$, $B=0$. Both second-harmonic vectors lie in the fundamental plane, giving its mirror. The two normal components of $p,q$ vary the two components of $B$ independently.
* **Linear fundamental.** $\mathrm{rank}[u,v]=1$ and the projections of $p,q$ perpendicular to the fundamental axis are independent. Rank one in a real $3\times2$ matrix has codimension two. After a time shift put $u=Ue_1$, $v=0$. In the normal directions $\delta v_2,\delta v_3$, $dN=U(e_3\delta v_2-e_2\delta v_3)$. Hence $dB$ has full rank exactly under the stated projection condition. The full curve is then spatial and generically has no improper symmetry. Counting only the coplanar solutions of $B=0$ misses this entire stratum.

The exceptions are the simultaneous vanishing of both factors with rank two (codimension four), linear fundamental with dependent transverse projections (at least three), and $a=0$ (six). The first two can have additional symmetry. Generic here means transverse sampling by a smooth three-dimensional field. Codimension three allows isolated junctions. Special beam symmetries can instead pin higher degeneracies. The classification is local and does not require arbitrary global Maxwell boundary data.

## Which curves really are achiral?

For rank two any spatial symmetry preserves the fundamental plane and implements a rotation of the phase columns on it. For a noncircular ellipse the only permissible shifts are $0,\pi$ since the Gram matrix of the columns has unequal eigenvalues. The plane action has determinant $+1$, so an improper motion must reverse its normal. The second harmonic is unchanged under either shift. At zero shift this permits exactly planar trajectories. The half-period alternative requires $b=0$ and adds no cases.

For a circular fundamental all shifts are allowed on the plane. A nonzero normal component of $b$ must acquire a minus sign, so the shift must be $\pi/2$ or $3\pi/2$. A real plane rotation by either angle has no eigenvalue $-1$, forcing the entire plane part of $b$ to vanish. Conversely such a purely normal second harmonic admits that rotation followed by normal reflection. For instance $a=e_1+i e_2$, $b=e_1+e_3+i e_2$ gives a zero of $h$ without this symmetry.

For a nonzero linear fundamental use the phase choice above. Shift zero admits an improper symmetry precisely when all vectors span at most two dimensions. Shift $\pi$ must negate the axis and fix $p,q$. This is possible exactly when both are perpendicular to the axis, realized by reflection in the transverse plane. If $a=0$ there is always a plane containing the lone harmonic. This list exhausts improper operations with time translation because distinct Fourier coefficients must transform separately.

For conventions also admitting reversal, a finite trigonometric test covers every rank. Put $X=[u,-v,p,-q]$ and $T=\mathrm{diag}(R(\tau)D_\epsilon,R(2\tau)D_\epsilon)$ with $R$ the ordinary plane rotation and $D_\epsilon=\mathrm{diag}(1,\epsilon)$, $\epsilon=\pm1$. For $t\mapsto\epsilon t+\tau$ the required condition is
$$
 (XT)^T(XT)=X^TX .
$$
This equality is necessary and sufficient for $OX=XT$ with $O$ orthogonal, by extending the column isometry. At rank three its determinant is the ratio of corresponding nonzero three-column minors of $XT$ and $X$. At lower rank either determinant can be chosen on the complement. Thus setting $\epsilon=-1$ and requiring negative determinant decides the additional cases by polynomial equations in $\cos\tau,\sin\tau$ on the unit circle. This concerns parametrized trajectories.

## Complete loop data in a fixed frame

On a contour avoiding zeros set $m_A=\mathrm{wind}(A)$ and $m_B=\mathrm{wind}(B)$. The measured index is $m_h=m_A+m_B$. There is also a $\mathbb Z_2$ index. To see completeness, write the polar decomposition
$$
 [u,v]=F S,\qquad F^TF=I_2,\quad S>0 .
$$
Complete $F$ with its oriented normal to an $SO(3)$ frame. Positive symmetric $S$ with unequal eigenvalues is parametrized by $S^2$ via its trace and the two traceless coordinates. Those coordinates are precisely $\mathrm{Re}A,\mathrm{Im}A$, and the trace must exceed their radius. The radius and excess trace are contractible positive factors. In the moving frame $b$ has two unrestricted complex components and a nonzero complex normal component. The latter's conjugate times a positive factor is $B$. Consequently the nonzero-signal space retracts to
$$
 SO(3)\times S^1\times S^1,\qquad
 \pi_1=\mathbb Z_2\times\mathbb Z\times\mathbb Z .
$$
Frame parity is the sign change of a continuous unit-quaternion lift. This is a classification of lab-frame amplitude loops, before quotienting by pointwise changes of time origin. A winding time-origin change of degree $r$ adds $2r$ to $m_A$, subtracts $2r$ from $m_B$, and changes frame parity by $r$ mod two. A global choice of time origin changes none of the indices.

For an oriented small transverse disk, the integer sign of a simple zero of $F_0=A$ or $B$ is the sign of the real Jacobian of $(\mathrm{Re}F_0,\mathrm{Im}F_0)$ in disk coordinates. The triples (frame parity, $m_A,m_B$) are
$$
 (0,\pm1,0),\qquad(0,0,\pm1),\qquad(1,0,\pm1)
$$
in the order listed. The frame extends across the first two disks. At the third the normalized transverse second column of a Gram–Schmidt frame rotates once around the fixed first column. Gram–Schmidt and polar frames are homotopic by continuously deforming the positive triangular factor to the identity on full-rank matrices. Thus the planar and linear lines are locally distinguishable even for the same scalar winding. The major-axis phase of the fundamental has the usual half-turn index $m_A/2$ relative to a regular local frame.

## Stable crossings of linear and planar branches

At a nonzero linear fundamental fix a **constant** time shift so $u\ne0$ nearby. Choose a smooth oriented orthonormal frame with first axis $u/|u|$. Write $n=(N_2,N_3)$ and let $M$ have rows $(p_2,p_3)$ and $(q_2,q_3)$. Then $(\Re B,-\Im B)=Mn$. Variation of the perpendicular part of $v$ spans both components of n. Independent changes in $p,q$ span all entries of M. The rank-one locus of M at $n=0$ therefore has codimension three in amplitude space. Rank zero there has codimension six and is generically absent.

Assume a three-dimensional sampling transverse to this codimension-three stratum. Thus $d(n_2,n_3,\det M)$ is invertible at the junction. After fixed row and column permutations take $M_{11}\ne0$, and put
$$
 x=M_{11}n_2+M_{12}n_3,\quad y=n_3,\quad z=\det M/M_{11}.
$$
With entries and transverse coordinates relabelled after permutation, these are smooth local coordinates by the inverse function theorem. Subtracting $M_{21}/M_{11}$ times row one from row two reduces the zero equation exactly to $x-i z y=0$ in complex notation. The smooth target shear is homotopic to the identity through invertible maps. A target reflection reverses all winding signs together. The linear branch is $x=y=0$, the rank-two planar branch is $x=z=0$ off the crossing, and their distinct tangents lie in the common plane $x=0$. At the crossing itself the full curve is planar, $A\ne0$ and $dB$ has real rank one.

Orient $(x,y,z)$ positively and use the reduced complex sign convention. For the linear branch oriented along $+z$ use disk coordinates $(x,y)$, giving $m_B=-\operatorname{sgn}z$. For the planar branch oriented along $+y$ use $(z,x)$, giving $m_B=\operatorname{sgn}y$. Both signs reverse on continuing a fixed orientation through the crossing. With **outward** orientations on a small sphere the two linear legs each carry $(1,0,-1)$ and the two planar legs each carry $(0,0,+1)$ in the order (frame parity, $m_A,m_B$). This follows from the regular disk computation above. Both integer charges sum to zero and the parity sum is zero modulo two. A reversal of the coordinate orientation changes all integer signs together.

Under a sufficiently small $C^1$ perturbation of the amplitudes, the chosen pivot stays nonzero and the triple $(n_2,n_3,\det M)$ retains a unique transverse zero in a sufficiently small neighborhood. For instance use the original triple as coordinates on a ball and apply the contraction theorem to the displacement from identity on a smaller closed ball. The same reduction there gives the crossing again. This persistence uses the factorization by the real cross product. Perturbations of the scalar $B$ without that structure need not preserve it.

## Conservation and perturbations

For an axially covariant beam $a(\varphi)=e^{ij_1\varphi}R_z(\varphi)a(0)$, $b(\varphi)=e^{ij_2\varphi}R_z(\varphi)b(0)$, $j_i=\ell_i+\sigma_i$, one obtains $m_A=2j_1$, $m_B=-j_2$ on a nonzero circle. Hence the oriented sum piercing a spanning disk is $2j_1-j_2=C$. The frame parity is $1+j_1$ mod two from the spatial rotation and phase rotation. More generally excise small disks around zeros from a transverse section and sum windings on the resulting boundary. The two integer sums and parity sum are separately conserved. Perturbing the beams can remove axial symmetry without changing these sums if the boundary stays nonsingular. Even a zero total scalar charge need not permit clearing the disk.

Every transverse line persists locally under sufficiently small smooth perturbations by the implicit function theorem. A higher-charge line can split. At exceptional points one must use contour charges, not the rank of the scalar differential alone. A null triple removes the loop obstruction in amplitude space, without promising that a particular family of Maxwell beams can realize the deformation. The angular winding of [chiral topological light](https://doi.org/10.1038/s41566-024-01499-8) is the input. The results above refine it for the spatial zero set, distinct from [polarization knots](https://arxiv.org/abs/2007.13307) or a [transverse interference geometry](https://www.nat.vu.nl/~tvisser/LissajousSingularities.pdf).
