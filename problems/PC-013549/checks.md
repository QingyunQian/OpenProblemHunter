# Verification notes

## Normalizations

The overlap threshold for full trace norm $d$ is $1-d^2/4$ in squared overlap. The radius for the Lanczos tail is therefore $d_Y/2$. With $d_Y=0$ the tail disappears. At a zero recurrence coefficient the prefix is invariant, so there is no division by that coefficient. The norm cap on the polynomial uses the positive cutoff only for divisions actually made.

## Mixed witnesses

Fixing the real overlap and norm of the retained polynomial leaves only two scalar constraints beyond trace on a candidate marginal. A supported rank-two Hermitian perturbation space already has four real dimensions. Minimization of the energy selects an extreme feasible point without imposing the objective as a fourth equality. First reduce one side, then the other, with the new first side held fixed. The final ground mixture is removed by a separate one-constraint argument.

## Lower-bound scale

The cumulative propagation mismatch is bounded by $\sqrt{2Tb}=\alpha/\sqrt{500}<0.045\alpha$. Also $\sqrt b/\alpha\le1/\sqrt{1000}<0.032$. For large $T$, $\sqrt b<0.001$. The numerical margins follow directly by squaring the positive constants. The ratio $g/(D d_Y^{2+\nu})$ grows at least as a positive constant times $T^{p\nu-4}$. The choice of $p$ is fixed before forming the family.
