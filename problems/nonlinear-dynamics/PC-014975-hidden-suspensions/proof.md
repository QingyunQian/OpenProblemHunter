# PC-14975 · A matched pair obstructs intrinsic classification of hidden attractors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14975) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12110#issuecomment-8175701166) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/f8a6948757a4b1edeb32ffd04b964c47fb54f562/problems/nonlinear-dynamics/PC-014975-hidden-suspensions)

## Result and quantifiers

Hiddenness alone implies **no separation by internal periodic-orbit data**. There are smooth dissipative flows on $\mathbb R^3$, one hidden and one self-excited in the sense of the question, with identical embedded attractor, identical vector field in a neighbourhood of it and identical return section. There is a whole family of such pairs. The section statistics below illustrate classical mixing hyperbolic dynamics. Hiddenness is irrelevant to those estimates. Neither the distribution of periodic orbits nor recurrence of thin layers in the reported hidden systems is settled here.

Here dissipative means a bounded absorbing region, with an attracting set having a trapping neighbourhood. The construction does not require negative divergence at every point. In particular a flow with a prescribed polynomial form, global divergence constraint or particular equilibrium inventory is a narrower class.

## Realization in three dimensions

Use the classical Plykin example of a smooth surface diffeomorphism with a one-dimensional expanding hyperbolic attractor and repelling points on the sphere. One may take an iterate to fix a repeller, preserve orientation, and restrict attention to a mixing cyclic component of the attractor by spectral decomposition. That component is itself an attractor for the iterate, using disjoint neighbourhoods of the cyclic components. Write $K$ for it. It has positive entropy, one expanding and one contracting direction. This existence input is the only specific example needed.

Here are details for passing to a disc. Take a small closed disc $D_0$ around the fixed source with $F^{-1}D_0\subset\operatorname{int}D_0$, using an adapted norm. The complementary closed disc is mapped strictly inside itself. Enclose it in a slightly larger disc and extend the embedding to an orientation-preserving diffeomorphism of that larger disc fixed near its boundary. This last step just fills the annulus between the two boundaries. Use the given map on a collar of the inner boundary and the identity on an outer collar, and interpolate the two oriented circle parametrizations by interpolating increasing lifts in product annulus coordinates. The dynamics on the smaller disc are unchanged. Rescale and call the disc map $f$.

An orientation-preserving smooth disk diffeomorphism fixed on a boundary collar is smoothly isotopic to the identity relative to a smaller collar (the standard disk isotopy theorem). Choose such an isotopy $f_t$ constant near $t=0,1$. In a solid torus with coordinates $(x,\theta)\in D^2\times\mathbb R/\mathbb Z$ use
$$
 \dot\theta=1,\qquad \dot x=(\partial_t f_t)\circ f_t^{-1}(x),\quad t=\theta\bmod 1 .
$$
This is smooth at the seam. Its periodic points on the zero section are exactly those of $f$ and the roof is one. The suspension $\mathcal A$ of $K$ is an attractor with no equilibria.

Embed the torus as a round torus around the vertical axis. Its boundary collar has just rigid rotation with angular velocity $2\pi$. Extend by this rotation throughout space and add $-\eta(|X|)X$ outside a ball containing the torus, with $\eta=0$ on the ball and one sufficiently far away, smooth and nonnegative. The exterior cannot cross the invariant torus boundary, and every equilibrium is on the axis, with an open neighbourhood disjoint from the basin. A larger ball absorbs bounded sets. This gives the hidden realization. The axis equilibria need not form a continuum. For example add an axial component $-z$ near the axis cut off radially before reaching the torus, leaving only the origin on the axis.

## Switching the basin test without moving an orbit on the attractor

Pick a point in the open basin outside $\mathcal A$ in the solid torus. It can be chosen in a trapping neighbourhood, with a positive future that eventually stays in a smaller trapping neighbourhood separated from the point. It is nonperiodic. A sufficiently small flowbox about the point has a central outgoing trajectory that never returns to the support of the modification. Indeed, after the initial passage the relevant finite orbit segment is compact and avoids the point, and the late tail is separated as just described.

In box coordinates $(x,y,z)$ the old field is $(1,0,0)$. With a smooth bump $0\le c\le1$ supported in the box and one near its centre replace it by
$$
 (1-c)(1,0,0)+c(x,-y,-z).
$$
The origin in this chart is a hyperbolic saddle. Its positive unstable branch has $\dot x=1-c+cx>0$ all the way out and then follows the unchanged outgoing trajectory to the attractor. Every neighbourhood of this equilibrium meets the basin. One may keep the basin test robust to small perturbations since the branch enters an open trapping region. The original attractor retains an unchanged trapping neighbourhood disjoint from the modification. This proves equality even of embedded orbits, transverse multipliers and physical periods, simultaneously at **all** periods. The argument works with any such isolated nonsingular attractor having a free incoming box.

## Classical filling results under additional hypotheses

I use Bowen’s periodic-point and maximal-entropy results (see [references](sources.md)) for the mixing hyperbolic return. The constant-roof suspension itself need not be mixing.

Let $h>0$ be the topological entropy of the mixing return on $K$. The primitive cycles of period $n$ have number $\exp(nh+o(n))/n$. Give their $n$ hits equal weights and pool them. These empirical measures converge to the unique maximal entropy measure on $K$, with full support. Thus each open patch meeting $K$ receives hits for all sufficiently large $n$. A region of measure-zero boundary gets its limiting mass fraction. This is a counting law, not time weighting of one typical chaotic trajectory by its physical measure.

To see the assertions, expansivity separates distinct period-$n$ points at one fixed orbit resolution. Periodic specification for a mixing hyperbolic basic set closes a separated length-$(n-m)$ family with a fixed extra gap $m$ at a smaller resolution, giving the matching entropy lower bound. Thus the fixed-point count is $\exp(nh+o(n))$. Proper divisors contribute at most $n\exp(nh/2+o(n))$. The periodic point equidistribution theorem of Bowen for mixing basic sets gives the stated limit, unchanged by this exponentially small removal. Equivalently, the uniform invariant measures on the separated exact-period sets have entropy-maximizing limits by the usual finite-block partition proof of the variational principle. Uniqueness and full support follow from the mixing hyperbolic coding.

For a precise meaning of layers, take a small Markov rectangle in the common section. Fix a compatible past word back to time $-m$. The associated subrectangle lies within distance $C\lambda^m$ of one local unstable plaque for some $\lambda<1$, in the ordinary smooth section metric. Indeed bracket a point with a reference plaque in that cylinder. By the Markov property the connecting stable segment pulls back inside a bounded local stable plaque for $m$ steps, so its present length is at most $C\lambda^m$. Use separate possible codes at boundaries. These strips cover all periodic hits at once. Their number can grow with resolution. There is no assertion that one fixed finite collection of smooth lines exhausts the attractor. Varying the return map by small hyperbolic perturbations or changing the common section by a smooth flow holonomy gives further examples.

## Interpretation

Stable contraction and symbolic mixing explain recurrence of thin sections and filling with period in this class. The construction rules out a general test based on these features even with unlimited data. A distinction in a restricted family requires additional coupling to the exterior basin, for example a theorem tying an unstable branch of an equilibrium to entry into the trapping domain. Presence of such an entry suffices for self-excitation. Conversely an open forward invariant neighbourhood of every equilibrium separated from that domain excludes it, when basin membership requires eventual entry. These are global tests. The theorem does not assign a universal growth exponent to all smooth chaotic flows.

The verifier checks primitive-cycle counting conventions on a separate symbolic example and the sign of the flowbox interpolation. Neither a specific transition matrix for Plykin's example nor numerical orbit discovery is required.

## A decision-theoretic consequence

For either construction choose the very same initial distribution supported on the attractor. Permit an observer to sample noisily and adaptively, with identical measurement kernels and randomness, but only using the restricted flow, its local derivatives and the embedding. Coupling the two experiments by the same initial point and random numbers gives identical transcripts inductively, even with data-dependent stopping. If such a rule outputs “hidden” with probability $q$, its error probabilities on the pair are $1-q$ and $q$. The worst is at least $1/2$, attained by a fair guess. This obstruction persists at arbitrary intrinsic resolution. A probe that starts near an equilibrium or otherwise explores the exterior basin escapes the argument.


## Scope of the conclusion

The construction settles a separation obstruction only. Periodic counts, filling and thin cylinders here follow from classical mixing hyperbolic theory independently of hiddenness. How periodic orbits populate the reported hidden examples and whether their thin layers recur both remain open.

[Sources and reproduction](README.md)
