# Analytical checks and research log

18 December 2026 UTC. [Selected record](trace/README.md)

* I started with the pressure expression from the positive cosmological constant bound in [Andréasson and Böhmer](https://arxiv.org/pdf/0904.2497). The constant upper barrier leaves a gap at a nonzero radius. The vacuum trajectory through the regular centre is a candidate for a sharper barrier because at fixed radius the matter mass can only decrease the radial metric factor $u$.
* In the comparison, an alternative check on the two derivative signs is to compare first at fixed $H$. One has
$$
 F(H,u,z)-F(H,U,z)=(U-u)\left(6-\frac{H^2+8z-4}{2uU}\right)\le0,
$$
and $F(h,u,z)-F(H,u,z)=(h-H)(3-(h+H)/(2u))\le0$ when $h\ge H$. The smaller surface root is strictly positive at every parameter in the open interval.
* For sharpness the algebra of the smaller root specifies the target but gives no distribution. Increasing the angular momentum cutoff as the shell thickness tends to zero keeps the radial momenta bounded in stretched variables. The density scales as the inverse thickness, whereas the radial pressure remains finite. The exact rescaling retains the rest-mass term in both the particle energy and the cutoff. In these variables the trace defect is $D=\int K/S\,dw\,dl$, bounded on the compact rescaled orbit. Thus the defect in (2) of the proof contributes only order $\epsilon$ in the stretched coordinate, consistent with conservation of the limiting $h$.
* An independent sign check at either matter edge uses the massive effective potential $e^{2\mu}(1+L_0/r^2)$. In the limit its log derivative with respect to log radius at a vacuum edge is $(1-z_0)/u^2-3$. This is negative at $U$ and positive at $V$. The return therefore has the correct direction for an exterior gap.
* Fixing the inner radius alone would give the correct limiting surface parameter but generally a different parameter at each finite thickness. The bracket for the inner radius in Section 4 enforces exact matching for every member. Time normalization only fixes the units of the conserved energy.
* These are analytical checks. The work does not depend on integrating an ODE numerically. No claim about dynamical stability or extension of the static coordinates through a horizon is needed.
