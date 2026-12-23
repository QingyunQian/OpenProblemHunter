# A radial two-rim continuation for a fixed massive-pentagon coefficient

## Revised result

The on-shell radial lift joins the two physical rims only at the specified perturbative coefficient. At finite coupling massless external-field loops can open cuts at zero in the same model, removing the joining interval. Massive external states, massless internal loops and six-point inclusive observables remain open.

### What is inherited from crossing theory

[Mizera, Bounds on Crossing Symmetry](https://arxiv.org/abs/2101.08266), Eqs. 9, 14 and 19–24, gives the uniform two-forest estimate $`G_{ij}\le1/4`$ and the all-loop subthreshold continuation under the stated mass assumptions. Section I includes massless external and massive internal particles. Taking the auxiliary momenta to zero specializes the linear invariant deformation to $`p_i\cdot p_j=z\,p_i^{(1)}\cdot p_j^{(1)}`$. The common square root below is a four-dimensional on-shell lift. Pairing the subthreshold interval with Schwarz reflection and checking a nonzero cut in this scalar example is the limited contribution. This is no new all-loop path theorem. The massless fields $`\phi_i`$ can themselves run in loops beyond the fixed order.
Choose the five-point $2\to3$ amplitude and its Hermitian conjugate. Here is a perturbative benchmark in four spacetime dimensions. All five external particles are massless, all virtual lines in the benchmark are massive. One deformation works simultaneously for every ordering of a massive pentagon. It connects opposite physical boundary values even when there is a genuine two-particle cut. The useful freedom is to change the overall energy, keeping the shape of the event fixed.

## What is continued

Use the convention $S=1+iT$ for connected scattering and strip the common $`(2\pi)^4\delta^4(\sum p_i)`$ as in Eq. (1.6) of [Crossing beyond scattering amplitudes](https://arxiv.org/abs/2310.12199). The two quantities are $`\langle345|T|12\rangle`$ and $`\langle12|T^\dagger|345\rangle`$, with that delta removed. For the raw connected strings restore $i$ on the first and $-i$ on the second according to the definition of $T^\dagger$. A fixed factor of $i$ in an externally chosen normalization is not analytically conjugated by changing momenta.

Take real scalar probes $`\phi_i`$, $1\le i\le 5$, and a massive real scalar $X$ of mass $`M>0`$ with vertices $`-g_i\phi_i X^2/2`$. Work at the coefficient of $`g_1\cdots g_5`$ in the connected scattering amplitude about the free theory, with tadpole subtraction. This coefficient can also be taken at degree zero in stabilizing quartics. It is a complete, UV and IR finite scattering coefficient. Each probe appears once, and the connected Wick contractions of the ten $X$ endpoints are precisely cycles through all five vertices. There are no missing gluings or external self-energy corrections at this order. All weights are real with the same sign after stripping $i$.

## Common path

Take real, signed all-outgoing null momenta $`p_i`$, with $`\sum p_i=0`$ and $`p_1,p_2`$ past directed. Use mostly-minus signature. In the complex $z$ plane go from $1+i0$ to $r$ in the upper half-plane and back to $1-i0$ in the lower half-plane, for instance along the two halves of the circle of diameter $`[r,1]`$. Lift by

$$
p_i(z)=\sqrt z\,p_i,\qquad \operatorname{Re}\sqrt z>0.
$$

The momenta never vanish, retain every mass shell and conserve total momentum. All invariant ratios, including any real physical sign pattern at the endpoints, are preserved. The path need not exchange two legs or change energy signs.

For each ordering let $`K_j`$ be successive cumulative sums around the cycle. Up to common real normalization its Feynman-parameter integral is

$$
F(z)=\int_{\alpha_j\ge0}\!\!d^5\alpha\,\delta(1-\sum\alpha)
\left[M^2-z B(\alpha)\right]^{-3},\qquad
B=\sum_{i<j}\alpha_i\alpha_j(K_i-K_j)^2 .
$$

This follows by combining the five denominators, completing the square and integrating a four-dimensional loop in the small-momentum domain. Write $L$ for the maximum absolute squared subset momentum over all subsets. Since $`\sum_{i<j}\alpha_i\alpha_j\le1/2`$, take e.g. $`r=M^2/(2M^2+L)`$. The integration simplex has a uniform gap at $r$ for every permutation. At nonreal $z$ the bracket cannot vanish, since its imaginary part could vanish only if $B=0$, when its real part is $M^2$. Compactness on closed pieces gives holomorphy under the integral, including a neighborhood of the joining point. This argument controls subfaces as well as the interior.

At the physical endpoint the only possible zeros have $`B=M^2>0`$. Thus the upper approach gives exactly $M^2-B-i0$, including on every singular face. More explicitly one may factor out $z^{-3}$ and take the boundary value of $M^2/z-B$ with uniform negative imaginary part. The lower approach gives $+i0$. Since the weights are real, the first is the time-ordered amplitude and the second its adjoint, with bra and ket exchanged. This verifies the boundary values rather than just the connectivity of complex kinematics. Work away from exact threshold endpoints or take distributional boundary values.

## Nontrivial check and range

Choose center-of-mass squared energy $s$ slightly above $4M^2$, with three final momenta of equal energies at mutual angles $120^\circ$, in the plane transverse to the beams. Then each final pair has squared mass $s/3$, and mixed incoming-outgoing pairs are spacelike. The total channel is the only open massive cut. Its two-$`X`$ cut is nonzero. At threshold $`q=(M,\mathbf0)`$ on each side of the intermediate pair. On the two-probe side every exchanged denominator is $`(q-k_i)^2-M^2=-2ME_i`$ with $`k_i`$ the future-directed physical momentum. On the three-probe side the first and last such denominators give a positive product. Every ordering contributes with the same nonzero sign to the product of the two trees. Continuity and positive two-body phase space give a nonzero discontinuity just above threshold. Small generic event deformations preserve it. The path therefore does more than identify two real tree values.

More generally the same proof applies to any finite set of absolutely convergent massive scalar graphs with massless probes. On the positive parameter interior their second Symanzik polynomial divided by the first is $`\sum\alpha_e m_e^2-z B_G`$. The two-forest expression makes $`B_G`$ real and bounded on the normalized simplex. Indeed each two-forest can be extended by one edge to a tree, and its complementary monomial is that tree's complementary monomial times one $`\alpha_e\le1`$. A finite graph-dependent multiple of the first polynomial bounds the sum. A positive mass minimum then gives a common small $r$, and absolute Euclidean convergence supplies domination on compact path pieces. This observation explains why the benchmark is insensitive to ordering.

This addresses only the fixed perturbative coefficient. Massless internal thresholds reaching zero can destroy the joining interval. No conclusion about those webs, inclusive cuts at six points, or a nonperturbative continuation of the full theory at finite probe coupling follows. See also [the asymptotic-observables discussion](https://arxiv.org/abs/2502.13021).

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
