# Adaptive photon counting with unknown future click times

## Convention and data

Use the local Fisher information with the continuous dark-outcome convention, equivalently four times the squared one-sided derivative norm of the square-root density at zero. This is the convention in which a dark port opening quadratically contributes information, needed already for number-state examples. For the alternative score evaluated only on positive-probability outcomes see below. All settings are fixed for the local estimation experiment at zero. Allow every lossless two-port unitary and time-resolved adaptive feed-forward, with no coupling between different times. Use ordered times $`t_1<\dots<t_n` with normalization and combinatorial factors absorbed into the amplitudes. Coincidences have zero measure for square-integrable wavepackets.

For each possible time list $`t` write the port vector $`x_t` from $`\Psi`. Let $`J` act as $`(a,b)\mapsto(b,-a)` on a single pair of amplitudes. Set

```math
g_t=\sum_j J_j x_t,\qquad c=\sum_n\int x_t^\dagger g_t\,dt,\quad y_t=g_t-cx_t,\qquad
D_t=(y_t x_t^\dagger-x_t y_t^\dagger)/(2i).
```

The centering is **global**, including vacuum. Here $`c` is imaginary and $`4\sum_n\int\|y_t\|^2` is the pure-state QFI. Assume finite derivative norm. The bounded photon-number case is enough for the main result.

A click path picks a unit product vector $`v` from a conditional orthonormal basis. On this outcome the centered amplitude and derivative are $`a=v^\dagger x_t` and $`b=v^\dagger y_t`. For $`a\ne0` the missing information relative to $`4|b|^2` is $`4(\operatorname{Im}\bar a b)^2/|a|^2`. For $`a=0` the contribution is $`4|b|^2` and none is missing. These identities follow by differentiating the modulus, with a right derivative at zero. They integrate by the Lipschitz bound for modulus and norm differentiability of the state. For each fixed time list the conditional product vectors form a complete orthonormal basis by branching on the earliest differing outcome. Equality therefore means that all leaf diagonals $`v^\dagger D_t v` vanish almost everywhere. This endpoint test alone would presuppose a policy.

## A test on the amplitudes that eliminates future controls

For each time prefix $`s=(t_1,\ldots,t_k)` and unit prefix product vector $`v`, use the scalar

```math
L(s,v)=|v^\dagger D_s v|
```

from the sector in which the record **ends here**. Use zero if this sector is absent, and include the empty prefix. For cutoff $`N`, start at length $`N` with $`V_N=L`. At all shorter prefixes recursively compute

```math
V_k(s,v)=L(s,v)+
\int_{u>t_k}\min_{(e_0,e_1)\in U(2)}
\sum_{j=0}^1 V_{k+1}((s,u),v\otimes e_j)\,du .
```

At the root integrate over the entire time domain. The condition is

```math
V_0(\varnothing,1)=0.
```

At a next click time $`u` use the two columns attaining the indicated minimum as the measurement basis, implemented by their adjoint as mixer. This specifies a setting as a function of running time even before it is known whether a click occurs. The minimum is **inside** the next-time integral and **outside** all subsequent ones. It is shared by both continuations and all possible later photon numbers.

Proof. The objective is total integrated absolute diagonal, whose zero set is exactly optimality. At each step fixing the basis leaves independent choices on the two resulting histories. Induction gives the displayed recursion. More explicitly, all functions are measurable in times and continuous in prefix vectors for almost every prefix. At the leaves this is immediate. Compact minimization preserves continuity. For integration use the sum over all extensions of the integrals of $`\|D_t\|_1`, finite almost everywhere by Cauchy–Schwarz and Fubini. This dominates uniformly because all suffix leaves are an orthonormal resolution and compression cannot increase trace norm. Measurability of the minimum follows by a countable dense set of bases. A measurable minimizer exists by compact continuous minimization, or choose the first closed cell meeting the minimizers at each level of a nested finite covering by cells of diameter tending to zero. Intersection is tested by equality of the cell minimum to the global one. Use arbitrary settings on null prefixes. This proves attainability as well as necessity, with no future information.

For unbounded counts with finite derivative norm the same construction works by taking increasing cutoffs. At every fixed depth the integrated trace-norm tail over extensions bounds the value error uniformly in the prefix vector, by extending a truncated policy arbitrarily. This tail tends to zero almost everywhere, so continuity and the recursion pass to the limit. The minimizing policy costs at most the limiting value on every truncation by telescoping the nonnegative recursion, hence also on the full record.

If one defines information by summing scores only over strictly positive outcomes at exactly zero, the extra requirement is $`b=0` on dark leaves. This is a different question, for which even the stated bare-counting special case can fail. The convention above is also obtained by a limiting scan for finite photon sectors with analytic amplitudes.

## Rank tests and special cases

Necessarily $`\operatorname{Tr}D_t=0` for almost every complete time list, by summing its diagonals. For exactly two photons this and the following real rank test are sufficient. At each first time $`s`, take the traceless matrix $`\operatorname{Tr}_2 D_{s,u}` as a real three-component Pauli vector $`b(s,u)`. Its essential span over $`u>s` must have dimension at most two. Equivalently test the rank of

```math
\int_{u>s} b(s,u)b(s,u)^T/(1+|b(s,u)|)\,du .
```

Choose a first axis orthogonal to this span. Indeed a first outcome must have zero conditional trace for almost every future time because the remaining basis is complete. The orthogonal axis gives both zero traces, then choose any axis perpendicular to each remaining conditional Pauli vector at the second click. This proves necessity and sufficiency.

The future constraint is substantive. Use one early time interval and three possible disjoint late packets. In the three alternatives choose maximally entangled port states

```math
(|+\mu\rangle|+Y\rangle+|-\mu\rangle|-Y\rangle)/\sqrt2,\qquad \mu=X,Y,Z
```

with Pauli eigenvectors. Suppress the nonzero scalar packet envelopes. The local reductions are maximally mixed, so $`c=0` and each trace vanishes. Since $`J=iY`, the first reduced defect is proportional to $`Y+\mu` by the perfect $`\mu,Y` correlation. These three axes span all of real three-space. No mixer succeeds, although each packet separately admits a policy.

For fixed number and a time-independent port ray, one traceless Hermitian matrix up to a nonnegative time factor suffices. At every step take an axis perpendicular to the Pauli vector of the first remaining reduction, leaving traceless conditional matrices, and iterate. Real amplitudes have $`c=0` and vanishing original diagonals. With no adjacent occupation components the tangent has disjoint support from the state and bare counting again works. For the ordered example (C32) in the source, the port vector is proportional to $`(1,-1,1+i,1+i)`. Its bare defect diagonal is proportional to $`(1,-1,1,-1)`. The first standard axis leaves both traces zero and the second conditional axes complete the construction.

## An exception to the claimed independent-source rule

The independent-source assertion cannot be recovered as written. Take **identical independent** sources, each in one normalized, everywhere positive temporal mode, with number amplitudes proportional to $`(1,1,i)` for counts $`0,1,2`. Every allowed single-source amplitude is nonzero. To meet even the all-orders hypothesis (C16), use coefficients

```math
c_m=e^{-1/2}\,i^{m(m-1)/2}/\sqrt{m!},\qquad m\ge0 .
```

These have finite number moments and no zeros. For either version the input is symmetric under exchanging ports. Its generator is antisymmetric under exchange, hence $`c=0`. The two-click ordered amplitudes for $`aa,ab,ba,bb` after removing a common envelope are $`(i h,1,1,i h)` with $`h>0` (respectively $`\sqrt2` and one). The $`aa` derivative is 2 and its defect diagonal is $`-2h`, so bare counting loses strictly.

A fixed balanced real mixer to the symmetric and antisymmetric ports diagonalizes exchange as parity of the antisymmetric count. The state has even parity and its derivative odd. Thus the mixer reaches QFI on the entire record. Both inputs are independent before the mixer. The issue in going from (C17) to (C18) is that a traceless two-by-two matrix with zero diagonal does **not** force the coordinate basis. For example a purely imaginary off-diagonal Hermitian matrix has zero diagonal in every real rotated basis. Restricting the first basis to a permutation loses valid policies.

## Driven emitters

The question specifies neither coupling matrices nor a drive waveform. Detuning alone does not determine the answer. Here are decisions for two explicit experimentally interpretable models.

* A driven two-level system with jump operators $`L_a=\sqrt{\gamma_a}|g\rangle\langle e|`, $`L_b=\sqrt{\gamma_b}|g\rangle\langle e|` in a common real port convention, arbitrary Rabi pulse and Hamiltonian detuning $`\Delta|e\rangle\langle e|` can be read by bare counting, on resonance **and** off. Collect all light and let the atom end in its ground state, with no other bath. In each ordered emission amplitude the two possible jump factors differ only by their real scalar. All drive and detuning dependence is in a common complex time envelope per list. The port vector is a real tensor power times this envelope, giving zero defect diagonal. More generally proportional jumps with a fixed complex port ray $`r` give $`\operatorname{Tr}D_t/\|x_t\|^2=(n-E n)\operatorname{Im}(r^\dagger J r)` for unit $`r`. Thus for fluctuating number a nonzero port helicity forbids equality. For fixed number the port-ray construction applies.
* Pulse-prepare a V emitter in $`(|e_a\rangle+|e_b\rangle)/\sqrt2` with equal decay rates $`\gamma` to the same ground through different ports, then turn the drive off. Take excited energies differing by $`\Delta` in the rotating frame. The single-photon amplitude is proportional to $`e^{-\gamma t/2}(1,e^{-i\Delta t})` for $`t>0`. The local imaginary phase derivative divided by intensity is $`-\sin(\Delta t)`. Global centering subtracts its time average. It is constant almost everywhere precisely for $`\Delta=0`. Thus at zero differential detuning bare counting succeeds, whereas any nonzero splitting fails the trace test for every mixer. A common shift of both levels cancels.

For other specified pure emitter outputs one may generate $`x_t` directly from the no-jump propagators interleaved with the selected port jumps and apply the same recursion. Unobserved environments leaving mixed light require a different QFI problem.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
