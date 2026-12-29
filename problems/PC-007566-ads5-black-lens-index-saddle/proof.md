# PC-7566 · Two-site stationary splittings at ratio 2/3 and a fixed-distribution obstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7566) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/11232#issuecomment-8161014387) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5f4e7c798ccd5736faef37dca7b9bc6cc4a8871c/problems/PC-007566-ads5-black-lens-index-saddle)

## The equal-spin leading potential

Work on the real unit circle and use the periodic cubic $B(t)=\{t\}^3-3\{t\}^2/2+\{t\}/2$. For three negative potentials summing to $-1$, write
$$
 V_\Delta(x)=\sum_i[B(\Delta_i+x)+B(\Delta_i-x)],\quad
 E_\Delta(\rho)=\iint V_\Delta(x-y)d\rho(x)d\rho(y).
$$
This concerns only the leading potential. Positional stationarity means $(V_\Delta*\rho)'=0$ on the support, as obtained by transporting the positions with smooth vector fields at fixed mass. Continuity of the force extends the almost-everywhere identity to the support.

## A family giving the requested fraction

The even periodic $C^1$ potential has zero derivative at 0 and 1/2. Thus every split $p\delta_0+(1-p)\delta_{1/2}$ is positionally stationary. Translate both sites together if a center constraint requires it. At equal $\Delta_i=-1/3$ the two potential values are $-2/9$ and $5/18$. The ratio to the one-site action is
$$
1-2p(1-p)(1-V_\Delta(1/2)/V_\Delta(0))
=-1/8+9(2p-1)^2/8.
$$
It equals $2/3$ for $p=(1\pm\sqrt{19/27})/2$. Moreover near that point in potential space put $r=V_\Delta(1/2)/V_\Delta(0)$. Choosing
$$p(\Delta)=(1+\sqrt{1-2/[3(1-r)]})/2$$
maintains the ratio on a neighborhood, since the radicand is strictly between zero and one there. Fractions may be approximated by integer occupations as $N$ grows. Changing the masses is a distinct variational problem. At the unequal solution, the two effective potentials differ by $(2p-1)(V_\Delta(0)-V_\Delta(1/2))$, so equal support potential would exclude it.

## A restricted exclusion with a global matching hypothesis

Suppose instead one **fixed** probability distribution matches the same fraction throughout the entire open negative simplex and is positionally stationary at its center. Let $\mu=\rho*\tilde\rho$ be its difference law. The continuous odd periodic function $h=B*\mu-(2/3)B$ then satisfies $h(x)+h(y)=h(x+y)$ for positive $x,y$ with $x+y<1$. Hence $h$ is linear there by rational subdivision and continuity, and zero by periodicity. A local matching identity alone does not give this extension. All nonzero Fourier modes of $B$ are nonzero (integrate by parts three times). Uniqueness therefore gives
$$\mu=(2/3)\delta_0+(1/3)\,dx.$$
There is exactly one atom of $\rho$, of mass $\sqrt{2/3}$, since two different atoms would give a nonzero separation atom and the zero-separation mass is the sum of squared atom masses. Translate it to zero. At the center $V''$ is 6 for circular distances below 1/3 and $-12$ above 1/3, with continuous first derivative. Thus the effective potential is strictly convex on $(-1/3,1/3)$ and strictly concave on the complementary open arc: the atomic mass alone forces the sign even allowing the worst curvature of the remainder. The force vanishes at most once in each arc and possibly at the two endpoints. This cannot support the non-atomic remainder. The contradiction uses positional stationarity only, without an equal-value assumption.

I withdraw the overall exclusion of a black-lens contribution. A critical measure is not a contribution to the full index. No statement about the relevant contour, cancellations, Jacobian bounds, continuous Bethe families or subleading phases follows.


## Scope of the conclusion

Real holonomies in the leading equal-spin potential only. The fate of individual contributions to the index remains open.

[Sources and reproduction](README.md)
