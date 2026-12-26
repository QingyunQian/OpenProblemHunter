# The six-point loop adds no constraint to the common tube

Use the mostly-plus metric and the requested **all-incoming** momenta $`p_i`$, with positive real energies for legs 1, 2 and negative real energies for legs 3–6 at the physical point. [The source, before Eq. (1.2) and in Eqs. (3.8)–(3.14)](https://arxiv.org/pdf/2502.13021) uses all-outgoing momenta $`k_i=-p_i`$. Its Fourier kernel and the damping variables are therefore

```math
e^{-i\sum k_i\cdot x_i}=e^{+i\sum p_i\cdot x_i},\qquad
q_i=\operatorname{Im}k_i=-\operatorname{Im}p_i,\qquad
\sum_i p_i=\sum_i q_i=0 .
```

The log modulus is $`\sum_i q_i\cdot x_i`$. In particular a spectral cut with the group $`A`$ on the left can carry physical momentum $`-\sum_{i\in A}p_i`$, since translating that group by $`y`$ gives phase $`e^{ik\cdot y}`$ for an intermediate future momentum $`k`$. Let $`K`$ be the closed future Lorentz cone, $`K^\circ`$ its interior and $`O=\{3,4,5,6\}`$. The strict local cone from the full causal support is

```math
\boxed{\ q_i+q_j\in K^\circ\quad(i<j,\ i,j\in O),\qquad\sum_i q_i=0.\ } \tag{1}
```

In terms of the original all-incoming variables, all six $`\operatorname{Im}(p_i+p_j)`$ with $`i,j\in O`$ must be **past timelike**. For instance the Fourier factor of such a pair displaced by $`Y\in K`$ has modulus $`\exp[-\operatorname{Im}(p_i+p_j)\cdot Y]`$. This is the common exponential damping cone before any envelope-of-holomorphy extension. Its on-shell intersection depends on the real velocities. In particular it is empty close to sufficiently slow final particles, and nonempty on an open set of fast configurations.

## The individual diamond

Translate $`x_1=x_2`$ to zero. Put $`x_4=x_5=Y`$, $`x_3=U`$ and $`x_6=V`$. The diamond is

```math
Y\in K,\qquad U,Y-U,V,Y-V\in K .
```

Exponential decay means $`(q_4+q_5)\cdot Y+q_3\cdot U+q_6\cdot V<0`$ for all nonzero configurations. An explicit test with only a single causal vector to vary is

```math
-\left(q_4+q_5+\tfrac12(q_3+q_6)\right)\cdot Y
 >
 \frac12\sum_{i=3,6}
 \max\left\{|q_i\cdot Y|,\sqrt{(q_i\cdot Y)^2-q_i^2 Y^2}\right\}
 \quad (Y\in K,\ Y^0=1). \tag{2}
```

For timelike $`Y`$ work in its rest frame, of duration $`T=\sqrt{-Y^2}`$. At intermediate time $`u`$ the available spatial radius is $`\min(u,T-u)`$. The minimum of $`-q\cdot U`$ occurs at $`u=0,T/2`$ or $`T`$ since the minimized function is piecewise linear. It is $`T(q^0-\max(|q^0|,|\mathbf q|))/2`$ in that frame. The two minimizations are independent, yielding (2). For null $`Y`$ the intervals are the segment $`[0,Y]`$ and the same formula applies. Compactness after normalization gives a uniform strict margin. Treating the two paths as independent integrations over four edge displacements would miss the equality of their total displacement.

## Reduction of the full support to pair tests

Here the support means the threshold and causal-order support used in the cited construction. The generic channel has the usual stable-particle gaps after external current reduction. A nontrivial cut that can propagate forward has a future side consisting of at least two outgoing legs and no incoming legs, with the full outgoing set also allowed. To recall the argument, a single outgoing reduced current is below its continuum threshold. A cut with one incoming on each side could carry future physical energy only if one of the incoming particles could supply the other outgoing particles on its side plus the states on the cut, contradicting the stable external gap. A future side containing both incoming legs has the wrong energy sign. A set of at least two outgoing particles is already an allowed multiparticle channel at generic kinematics. These are the ordinary thresholds, away from equality. Extra selection rules or dynamical cancellations can reduce actual correlator supports. The question concerns the common domain inferred from the specified essential-support method.

Group coincident insertions into vertices ordered by causal precedence. Every proper nonempty upward-closed set of vertices must have an allowed future-side label set. Indeed for a forbidden cut one subtracts the product of the two time-ordered groups, which vanishes in momentum space near the real point by its intermediate spectral resolution. In position space the difference vanishes wherever the proposed future group can be put last in causal time order. This holds for an upward-closed set by spacelike commutativity. Conversely the Boolean intersection of these causal support restrictions excludes exactly the configurations admitting a forbidden such cut. This is the higher-point version of the subtractions in (3.3)–(3.9).

The upward closure of either incoming vertex must therefore be the entire set. Thus both incoming legs coincide at a common minimum. Every maximal vertex in a nontrivial configuration must carry at least two outgoing legs. These conditions also suffice since every nonempty upper set contains a maximal vertex. Consequently there are only two cases.

1. Two distinct maximal vertices each carry an outgoing pair. The configuration is the sum of two **pair rays**, where a pair ray places just that pair at any $`Y\in K`$ and all other legs at the origin.
2. There is one maximal vertex. Choose two of its outgoing legs, say 4 and 5. All remaining insertions are between the minimum and this maximum, precisely the diamond above, allowing its degenerations. This includes any extra comparability between $`U`$ and $`V`$.

Each pair ray occurs already in the tree support, for instance by collapsing one daughter of the two-pair split. Denote it by $`R_{ij}(Z)`$. The decisive decomposition, in configuration space modulo translations, is

```math
(U,Y,Y,V)=R_{34}(U/2)+R_{35}(U/2)+R_{46}(V/2)+R_{56}(V/2)
       +R_{45}\!\left(\frac{Y-U}{2}+\frac{Y-V}{2}\right).
```

Every argument on the right is future causal. The equality holds separately at each outgoing leg. Thus adjoining loops does not enlarge the convex cone generated by tree supports. Since strict negativity on a pair ray is exactly the corresponding condition in (1), this proves necessity and sufficiency. The single diamond by itself is governed by (2), which need not impose all the pair tests. This argument deals with simultaneous damping, and makes no claim that the sum of different analytic pieces cannot extend further.

## Mass-shell test near the prescribed point

For real external four-momenta $`P_i`$ define $`\mathbf v_i=\mathbf P_i/P_i^0`$ (unchanged by crossing an outgoing momentum to incoming notation). Linearizing the complex shells gives $`P_i\cdot q_i=0`$. The following test at arbitrary generic kinematics uses only the four outgoing velocities. Find four spatial vectors $`\mathbf b_i`$ satisfying

```math
\boxed{\ \mathbf v_i\cdot\mathbf b_i+\mathbf v_j\cdot\mathbf b_j
 \ \ge\ |\mathbf b_i+\mathbf b_j|+1,\quad i<j\text{ in }O .\ } \tag{3}
```

It is a finite second-order cone feasibility problem. The unit margin is equivalent to strict inequalities by common rescaling. Set $`q_i=(\mathbf v_i\cdot\mathbf b_i,\mathbf b_i)`$ for the outgoing legs. One can always split the remaining sum between the two incoming tangent spaces since $`P_1^\perp+P_2^\perp`$ is the full vector space for nonparallel incoming momenta. There are no further conditions. The conservation map on the product of complex shells is a submersion for the same reason. Thus a strict solution specifies the tangent of an exact on-shell arc $`p_i=P_i-i\epsilon q_i+O(\epsilon^2)`$ preserving (1) for small positive $`\epsilon`$.

For completeness, **arbitrarily close points** of the on-shell tube exist iff the homogeneous weak version of (3), replacing $`+1`$ by $`+0`$, has a nonzero solution. Necessity follows by normalizing the negatives of the outgoing imaginary parts along a convergent sequence and using $`\operatorname{Re}p_i\cdot\operatorname{Im}p_i=0`$ exactly. For sufficiency no $`\mathbf b_i`$ can vanish in a nonzero weak solution. Otherwise all remaining tangent vectors must be causal and hence zero, being orthogonal to a timelike momentum. Perturb each outgoing velocity by $`\delta\mathbf b_i`$ for small $`\delta>0`$. This increases every left side strictly and leaves all velocities subluminal. Reconstruct real momenta with those velocities at their fixed masses. The incoming pair can absorb the small change of total momentum by the real submersion argument. Now apply the strict arc construction at this nearby real point. The weak test can itself be run as finitely many convex tests by setting one component of one $`\mathbf b_i`$ to $`1`$ or $`-1`$ in turn.

**Checks on the dependence on kinematics.** Put $`a_i=\mathbf v_i\cdot\mathbf b_i`$. Squaring the pair bounds and summing gives for strict feasibility

```math
2\sum_i|\mathbf b_i|^2+\left|\sum_i\mathbf b_i\right|^2
 <2\sum_i a_i^2+\left(\sum_i a_i\right)^2
 \le6\max_i|\mathbf v_i|^2\sum_i|\mathbf b_i|^2 .
```

Below speed $`1/\sqrt3`$ for all four in one frame even weak nonzero feasibility is impossible. Conversely for equal outgoing masses take velocities $`v\mathbf n_i`$ along the unit radii of a regular tetrahedron. With $`\mathbf b_i=\mathbf n_i`$ the pair time components are $`2v`$ and the spatial norms $`2/\sqrt3`$. This exhibits a sharp transition on this family and strict feasibility above the transition persists under small generic perturbations. The mass shell thus matters even though the loop has no effect on the common off-shell cone.

**Exact sign check on the shell.** For example, take all masses one, $`v=0.8`$, $`z=v/\sqrt{1-v^2}+i\epsilon`$ and $`E=\sqrt{1+z^2}`$. With the roots continued from positive values and a real unit vector $`\mathbf e`$, set

```math
p_{1,2}=(2E,\ \pm\sqrt{4E^2-1}\,\mathbf e),\qquad
p_i=(-E,-z\mathbf n_i)\quad(i\in O).
```

These momenta conserve exactly and have $`p_i^2=-1`$. On a pair ray with $`Y^0=1`$ the maximum real Fourier exponent is $`-2\operatorname{Im}E+2\epsilon/\sqrt3`$, strictly negative for small positive $`\epsilon`$ since $`\operatorname{Im}E/\epsilon\to v`$. Also $`\operatorname{Im}[-(p_i+p_j)^2]>0`$ for every final pair, since both the real and imaginary pair momenta are past timelike. [The check](check.py) tests these signs directly using the all-incoming Fourier kernel.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
