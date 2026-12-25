# PC-12616 · 25 December 2026 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6774#issuecomment-8049639033) · [Revised proof](proof.md) · [New test](revision_check.py) · [Output](revision_output.txt)

The causal mechanism is established in the literature. The added test tracks the actual two-argument response support, normalization, subtraction and discarded histories. The shared-pointer counterexample concerns an approximation. No unconditional conclusion for every microscopic QTP realization follows.

### A middle-dependent calculation

Choose four real smeared free massive scalar fields $`F,A,B,R`$ in small regions. Let $`F`$ be the sender, $`A,B`$ the two lobes of the middle, and $`R`$ the receiver. Take $`[F,A]=i\alpha I`$ and $`[B,R]=i\beta I`$ with $`\alpha\beta\ne0`$, all other cross commutators zero. For example use centers $`(0,0),(d,0),(2d,L),(3d,L)`$ in time and one space coordinate, with $`L>4d`$. Take small supports and $`d`$ in a timelike interval where the massive Pauli–Jordan function is nonzero. The two middle lobes are spacelike. These conditions are stable under sufficiently small smearings.

The sender is $`U_s=e^{-is F}`$. In laboratory order use a single oscillator pointer $`[Q,P]=iI`$ first at $`A`$ and then at $`B`$,

```math
U_A=e^{-ig A P},\qquad U_B=e^{-ih B Q}.
```

The field operators commute with the pointer. The product is an explicitly nonlocal approximation to an extended detector because the same canonical pair is used at both lobes without a propagation delay. No middle outcome is selected. Couple the receiver to a qubit initially in its ground state by $`e^{-i\epsilon R\sigma_x}`$ and measure the excited population. This gives the bounded effect $`\sin^2(\epsilon R)`$ and its complement. The leading click term is the quadratic kernel from the smeared $`R`$ on opposite contour branches.

Tracing the middle on both branches amounts to pulling this effect through both middle unitaries and evaluating in the initial pointer state. The Weyl relations give $`U_B^\dagger R U_B=R-h\beta Q`$, $`U_A^\dagger Q U_A=Q+gA`$, $`U_s^\dagger A U_s=A-s\alpha`$. Consequently the effective receiver argument is

```math
Y_s=R-h\beta(Q+g A)+gh\alpha\beta s.
```

These identities can equally be verified on the bounded characteristic functions by the spectral calculus for commuting field and pointer operators. In a product of the field vacuum and a centered Gaussian pointer, write $`v=\operatorname{Var}(Y_0)`$ and $`d_s=gh\alpha\beta s`$. The exact unconditional click probability is

```math
p_s=\tfrac12[1-e^{-2\epsilon^2v}\cos(2\epsilon d_s)],\qquad
p_s-p_0=e^{-2\epsilon^2v}\sin^2(\epsilon d_s).
```

It is generically positive and vanishes when either lobe is absent. Distinct spacelike pointers, without common noncommuting variables, eliminate the shift even for correlated preparations. The same is true if the middle is absent. Here no independent two-region signal is possible. The sender-dependent shift is mediated by the forbidden apparatus commutator. In particular this is a fixed-bin model testing an approximation, with no claim to a duration-consistent vacuum-null time POVM.

### Calibration dependence

A fixed background leaves the displayed difference unchanged. Recomputing the entire vacuum response separately at each setting cancels it for the vacuum input. For a coherent input with $`Y_0`$ mean $`\mu`$ and unchanged variance, the difference of these vacuum-subtracted responses is

```math
\tfrac12 e^{-2\epsilon^2v}\big[\cos(2\epsilon\mu)-\cos(2\epsilon(\mu+d_s))+\cos(2\epsilon d_s)-1\big]
=2\epsilon^2\mu d_s+O(\epsilon^4).
```

A displacement can set a nonzero $`\mu`$ because $`R`$ has a nonzero canonical pairing. These subtracted responses need not be probabilities. Positivity and the no-record complement must be checked independently.

### Relation to earlier causal results

[de Ramón, Papageorgiou and Martín-Martínez](https://arxiv.org/pdf/2102.03408), Section V immediately after Eq. (39), isolate the spacelike detector-current commutator left over after field microcausality. Their Section VI studies the perturbative orders for three detectors and the absence of the low-order signal in that setup. Our shared pointer makes exactly that failed condition visible in an inclusive marginal with an exact finite-coupling expression. The powers here refer to a classical source, two pointer couplings and a qubit readout, so the order counting must follow these specific vertices.

[Bostelmann, Fewster and Ruep](https://arxiv.org/pdf/2003.04660), Theorem 2, give a stronger operator identity for local scattering maps and a local final observable under their geometric assumptions. The causal part here relies on the same localization principle. Its additional use is a diagnostic for a record represented by a kernel whose field arguments can extend beyond the named receiver region. One must check the causal support of both arguments, the inclusive branches and any changing subtraction or normalization. A bounded record label by itself supplies none of these checks. The counterexample deliberately violates the local coupling assumptions of those results.
