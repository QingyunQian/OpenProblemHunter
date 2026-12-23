# PC-15355 | Two dipoles rule out a positive transition kernel in the KLM scheme

Use the complete color-singlet evolution of [Kovner, Lublinsky and Mulian, Eqs. (2.10)–(2.13)](https://arxiv.org/pdf/1405.0418), with the sharp longitudinal separation and transverse kernels and subtractions there. Use the ordinary Wilson lines of that equation, without a finite composite-operator redefinition. Write the backward generator as $\alpha L_1+\alpha^2L_2+O(\alpha^3)$ at fixed kinematics, $\alpha=\alpha_s$. The sign relating a Hamiltonian to a backward generator will not matter. Only a separated-point mixed difference of its cubic symbol will be needed, so diagonal subtraction conventions within that formula drop out.

## A necessary test even with auxiliary variables

At a given configuration take real functions $F,G$ vanishing there. For a positive transition law from that configuration, apply Cauchy–Schwarz to their values after a step, divide the expectations by the step length and take the right derivative. Thus

$$
 |L(FG)|^2\le L(F^2)L(G^2).
$$

An arbitrary initial conditional law of auxiliary variables gives the same test. All products below are linear combinations of gauge-invariant correlators, including constants. Suppose $dG=0$, $L_1(F^2)=0$. Since $G^2$ vanishes through third order and $FG$ through second order, the right side is $O(\alpha^2)O(\alpha^3)$, while the left starts with $\alpha^4|L_2(FG)|^2$. Hence

$$
 L_2(FG)=0. \tag{1}
$$

This allows jumps and higher-order completions. A generic objection to truncating a derivative expansion at third order would not suffice here.

## A commuting background

Use $H=\operatorname{diag}(1,-1,0)$, $U_s=\exp(i\theta_s H)$ at all transverse points. Write $D_{ij}=\operatorname{Re\,tr}(U_i U_j^\dagger)$ in the fundamental. All marked points below lie on one transverse coordinate axis. Choose

$$
 w_1=3,\quad w_2=1/2,\quad p=4,\quad q=5,\qquad
 \theta_{w_1}=\pi/2,\quad\theta_{w_2}=\theta_p=\theta_q=0.
$$

Take $F=D_{w_1w_2}-1$, $G=3-D_{pq}$. In real rotation coordinates $F$ has opposite nonzero Cartan gradients proportional to $H$ at its endpoints, identical on the left and right. The first derivative of $G$ vanishes and its Hessian is the invariant metric times the product of endpoint signs at $p,q$, since $G$ starts with $\tfrac12\operatorname{tr}(X_p-X_q)^2$ for Hermitian infinitesimal rotations. The LO squares act through $J_L(x)-S_A(z)J_R(x)$ with $S_A$ the adjoint Wilson line, up to transpose convention. Their action on $F$ vanishes at every commuting configuration above since all rotations fix $H$. Thus (1) is mandatory. Lower-order drift is immaterial.

## Isolating one color structure

Vary the angle independently in two small disjoint disks centered at $z=0,z'=1$, away from the marked points, from a baseline zero in both disks. Take the rectangular difference (both changes minus each single change plus baseline) of $L_2(FG)$. Every operator of order at most two annihilates $FG$ at each test configuration. Every cubic term with at most one emitted Wilson line vanishes in this difference, including the virtual terms. The only term left is the two-emission cubic $K_{JJSSJ}$. Ordering derivatives differently could only change lower orders.

In its notation $w$ carries one rotation and $x,y$ carry the other two. Only the assignment $w$ to $F$ and $x,y$ to $G$ survives. If a gradient of $F$ hits either emitted adjoint matrix, that matrix acts on a fixed Cartan vector and the two-disk difference vanishes. For the surviving assignment the color contraction, up to a common nonzero constant, is

$$
 H^a f^{acb}\left[(S_z^T S_{z'})^{cb}-(S_z S_{z'}^T)^{cb}\right].
$$

Indeed the Hessian supplies $\delta^{de}$ in the two terms of (2.10). On the real root planes the adjoint rotations have frequencies $2,1,-1$ up to orientation. The structure constants contracted with $H$ give their infinitesimal rotation, so the expression is a nonzero common multiple of
$C(\theta_z-\theta_{z'})=2\sin(2(\theta_z-\theta_{z'}))+2\sin(\theta_z-\theta_{z'})$.
Factors of $i$ from three rotation generators combine with the imaginary kernel to give a real answer.

For clarity the spatial factor can be checked directly in (2.11). Suppress its nonzero overall prefactor. With $X=x-z$, $Y'=y-z'$, $W=w-z$, $W'=w-z'$, the kernel contracts $X_iY'_j/(X^2Y'^2)$ with

$$
 \left[\frac{\delta_{ij}}{2|z-z'|^2}
 +\frac{(z'-z)_i W'_j}{|z'-z|^2 W'^2}
 +\frac{(z-z')_j W_i}{|z-z'|^2 W^2}
 -\frac{W_i W'_j}{W^2 W'^2}\right]\log(W^2/W'^2).
$$

At the disk centers the axial bracket is $1/2+1/(w-1)-1/w-1/(w(w-1))=1/2$. The signed sum over $w_1,w_2$ and independently over $p,q$ for $x$ and $y$ therefore gives

$$
 \tfrac12\log(9/4)(1/4-1/5)(1/3-1/4)\ne0 .
$$

This includes twice differentiation at the same endpoint. The swapped disks give the same contribution since both color and the spatial kernel (after $x,y$ exchange) are antisymmetric. The result persists on sufficiently small disks by continuity.

Finally make the angle changes $u(z)\ge0$ and $-v(z')\le0$ smooth bumps with small positive maxima. The mixed color factor is $C(u+v)-C(u)-C(v)$, strictly negative where both are positive by strict concavity near zero. The mixed integral has a fixed nonzero sign and is finite. All four backgrounds may be smooth and equal to the identity outside compact sets. Thus at least one violates (1).

This excludes a plain positive ensemble evolution for all deterministic initial configurations in this scheme through the requested order. It does not address signed estimators, nonlocal changes to the observables, or a restriction to specially prepared target measures. For context on the distinct running-coupling issue see [Altinoluk et al.](https://arxiv.org/abs/2310.10738).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
