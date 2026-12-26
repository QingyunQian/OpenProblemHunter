# A rational chain of cells with a through-orbit

**No under the assumptions stated.** The absence of rotational invariant circles does not ensure the existence of even one rotational zone made from the specified hyperbolic manifolds. Here is a real analytic example with two different elliptic chains of the same nonzero rational rotation. There is also a smooth variant with transverse homoclinics.

Use the bounded open annular region $`A=(\mathbb R/\mathbb Z)\times(0,1)`$, with area $`dx\,dy`$. The map extends past the two boundary circles, which bound the region and are excluded when testing for an interior rotational circle. A rotational circle means an essential simple closed curve, even if it is not a graph. This agrees with the topological distinction in [Meiss, Rev. Mod. Phys. 64, Sec. II](https://chaosbk.physics.gatech.edu/library/Meiss92.pdf). We use the zone requirement in PC-11396, motivated by [Questions VI of the turnstiles survey](https://arxiv.org/abs/1501.04364).

## Analytic map and its two chains

Take an integer $`q\ge2`$, $`0<c<1/2`$, and put

```math
r=2y-1,\quad s=\sin(2\pi qx),\quad
H=y^2(1-y)^2 s(1+c r s).
```

Write $`\Phi^t`$ for its Hamiltonian flow $`(H_y,-H_x)`$ and $`R(x,y)=(x+1/q,y)`$. For sufficiently small $`\tau>0`$ set

```math
F=R\circ\Phi^\tau,\qquad F^q=\Phi^{q\tau}
```

on the cylinder. The second equality follows from the translation symmetry. In a lift one must add one to the angular component on the right. The flow is complete on the closed annulus and fixes the walls pointwise. This is an exact area map since $`R`$ preserves $`y\,dx`$ and the change of that form along the Hamiltonian flow is exact by Cartan's formula. In particular the net action flux vanishes.

At fixed $`x`$ with $`s=1`$ the twist derivative is $`\partial_y F_x=\tau H_{yy}+O(\tau^2)`$. At the two walls $`H_{yy}=2(1\mp c)>0`$ in bottom-to-top order, whereas at $`y=1/2`$ it is $`-1`$. There are thus interior points of both signs along the same vertical line. The angular advance is nonmonotone.

Inside $`A`$ the factor $`1+2c r s`$ is positive, so $`H_x=0`$ requires $`s=\pm1`$. Then $`H_y=0`$ is equivalent to

```math
cs-4r-5cs r^2=0,\qquad r_s=\frac{2cs}{4+\sqrt{16+20c^2}} .
```

Only this root lies inside $`(-1,1)`$, by the signs at the endpoints and the quadratic formula. The mixed derivative vanishes there, and the two pure second derivatives both have sign $`-s`$. Thus all these equilibria are nondegenerate centers. Under $`F`$ they give two period-$`q`$ chains of respective actions $`(1+r_\pm)/2`$, both with rotation $`1/q`$. Small nearby closed level curves give librations permuted along each chain. For small enough positive $`\tau`$ the linear return at either center has nonreal unit multipliers, by the definite Hessian.

## No interior rotational invariant circle

The crosscut $`x=0`$ is invariant for $`F^q`$. On it

```math
\dot y=-2\pi q\,y^2(1-y)^2 .
```

Thus the forward $`q`$-step iterates of every interior point on this cut approach the lower wall, and backward ones approach the upper. Every essential circle in $`A`$ meets the cut since its complement is a rectangle. An invariant circle would therefore contain an orbit approaching the boundary, impossible by compactness in $`A`$. This proof even excludes an essential circle invariant under any positive iterate.

## No admissible zones

There is no hyperbolic periodic orbit. At a regular periodic point of period $`n`$, $`F^{qn}`$ is a flow return with eigenvector the nonzero Hamiltonian vector field and eigenvalue one. Its determinant is one, so both eigenvalues are one, excluding hyperbolicity of $`F^n`$. At the centers we already checked ellipticity. Even if the bounding walls are considered, the Hamiltonian linearization there is nilpotent and the $`q`$-step multipliers are one.

Hence no choice of primary homoclinic points on the required hyperbolic manifolds is possible. The sum of the specified zone areas is zero and the region has area one. Declaring the Hamiltonian cells themselves to be zones would change the boundary condition in the question. Their vertical sides run from one parabolic boundary to the other. They are not upper and lower homoclinic branches of a hyperbolic chain.

## Local homoclinics do not suffice either

For a smooth variant choose a small closed topological disk $`D`$ inside one positive cell, bounded by a regular level near its center. Its $`q`$ translates are disjoint. Modify the Hamiltonian in their interiors, equivariantly under $`R`$. The original flow on their boundaries remains unchanged. Keep the negative cells unchanged so that the twist sign change at $`s=-1`$ (opposite signs to the above) and the through-orbit persist. One may also keep the positive centers with small surrounding level curves unchanged.

Here are details to arrange a transverse tangle. In a coordinate ball off the center inside $`D`$, insert a scaled Duffing Hamiltonian

```math
B(X,Y)=Y^2/2-X^2/2+X^4/4
```

on a neighborhood of its two compact homoclinic loops and saddle, blending smoothly to the old Hamiltonian farther out in the ball. This can be done by translating and shrinking the coordinates of the portrait, with a squared scale factor on the Hamiltonian to preserve time. The level zero contains the loops by $`Y^2=X^2-X^4/2`$. Use the new time-$`\tau`$ map followed, before translation, by a localized Hamiltonian kick. On one loop take a regular point $`P`$ and a small flow box about it, disjoint from every nonzero time-$`n\tau`$ iterate of $`P`$. This is possible since both tails approach the saddle. Use local area coordinates $`(u,v)`$ centered at $`P`$ with the arc $`v=0`$ (a graph can be straightened by subtracting its ordinate). Take the kick to be the time-one map of $`\mu u^2/2`$ times a smooth cutoff equal to one near the origin and supported in the box, with $`\mu\ne0`$. Repeat in the translated disks.

In the frame undoing translation the orbit through $`P`$ is unchanged. Its stable tangent there is still the arc tangent: all strictly subsequent steps on the orbit avoid the support. The unstable tangent arriving there is sheared by $`(du,dv)\mapsto(du,dv-\mu\,du)`$ at that last kick. The tail statements follow also by using the unchanged local manifolds at the saddle and transporting through finitely many steps. The intersection is transverse and remains so for the $`q`$-step return. All operations are exact symplectic.

Every hyperbolic orbit of this version is confined to the disk cycle, since outside it the original periodic multipliers are unchanged. Its stable and unstable branches must be confined there too, by invariance and eventual proximity to the orbit. Their segments cannot form a rotational separator. In the lift they have no connection to the neighboring translated lift across a vertical through-cut. Even allowing local contractible lobes leaves the entire negative cells outside the disk cycle. Thus local homoclinic activity does not fix the missing global geometry.

This gives a counterexample to sufficiency, not a claim about the standard nontwist family in particular. Both examples have a single longitudinal rotation number. A conjecture requiring a nondegenerate rotation interval, specific boundary rotation data or an additional chain-ordering hypothesis would be a different question.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
