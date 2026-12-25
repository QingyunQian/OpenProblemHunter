# PC-3094 · 25 December 2026 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/6660#issuecomment-8045816827) · [Revised proof](proof.md) · [New test](revision_check.py) · [Output](revision_output.txt)

I withdraw the claim of a general reconstruction. Axioms 2 and 3 express the desired operator properties in preparation language. The scalar implementation still assumes Fock kinematics. A canonical prescription from a bare representation and vacuum, or independent physical axioms selecting one, is unresolved.

### Exact content of the statistical axioms

For each saturated family let $`M=N^\perp`$ using the trace pairing. By definition, invisibility for every normal preparation means $`U^*XU=X`$ for every $`X\in M`$. Thus $`G`$ is the unitary group of $`M'`$ even before closure of $`M`$ under multiplication. Here $`M`$ is self-adjoint, unital and ultraweakly closed. The closed span of the reversible differences has annihilator $`G'=M''`$ because a von Neumann algebra is linearly spanned by its unitaries. Axiom 2 therefore holds exactly when $`M=M''`$, equivalently when the equalizer is a von Neumann algebra. Under that condition $`G=\mathcal U(A)`$, and commutation of the two unitary groups in axiom 3 is equivalent to locality of the algebras. Saturation recovers all normal extensions of the specified restriction. These equivalences explain why the axioms alone do not solve the selection problem.

### One-particle construction with explicit extra input

Take the positive-energy irreducible massive spin-zero one-particle representation $`U_1`$ in four spacetime dimensions, extended to the wedge reflections by antiunitaries. Assume a specified equivariant identification of the vacuum Hilbert space with $`\Gamma_s(\mathcal H_1)`$, the vacuum going to the Fock vacuum. In this free model the isolated mass shell picks out the one-particle subspace. Identifying its symmetric powers inside the original space is extra data.

Use [Brunetti, Guido and Longo, Sections 2–3 and Remark 3.6](https://arxiv.org/pdf/math-ph/0203021). For the right wedge choose boosts of rapidity $`-2\pi t`$ and reflection in its edge, reversing time and the first spatial coordinate. Transport these choices covariantly to wedges $`W`$. Define

```math
\Delta_W^{it}=U_1(\Lambda_W(t)),\quad J_W=U_1(R_W),\quad
K(W)=\{\xi\in\mathrm{Dom}\,\Delta_W^{1/2}:J_W\Delta_W^{1/2}\xi=\xi\}.
```

Intersect $`K(W)`$ over wedges containing a double cone $`O`$ to get $`K(O)`$. Take the closed **real** span of all $`K(O)`$ with $`\overline O\subset D'`$ as $`K_{\rm out}`$. These operations do not require a field smearing map. For every unit $`h`$ in this real space require the vacuum law for $`Q_h=(a(h)+a^\dagger(h))/\sqrt2`$ in the specified Fock coordinates. Include all normal states passing the tests.

By the free scalar identification in Remark 3.6, the Weyl algebras corresponding to these double-cone subspaces are the free scalar ones. Strong continuity and the Weyl product law give precisely their exterior join from $`K_{\rm out}`$. Characteristic functions therefore give the same state family as the explicit field test above. The column argument, Reeh–Schlieder and scalar duality now identify the equalizer and its commutant. The localization construction is due to Brunetti, Guido and Longo. Its role here is to specify test directions independently of a list of field generators.

### A concrete ambiguity fixing even the one-particle states

In the reference Fock realization let $`V=I-2P_2`$ with $`P_2`$ the entire two-particle projection. It commutes with the representation, including its second-quantized reflections, and fixes the vacuum and one-particle space pointwise. Composing the identification with $`V`$ gives another admissible identification. The state families are conjugate, but differ as subsets on the given Hilbert space.

Indeed choose unit real localized vectors $`f\in K(D)`$ and $`h\in K_{\rm out}`$ with real $`c=\langle h,f\rangle\ne0`$. Spacelike commutation gives reality. Existence follows because the complex span of even one exterior double-cone space is dense by one-particle standardness. The coherent vector

```math
\psi_t=e^{-t^2/2}\sum_{n\ge0}(it)^n f^{\otimes n}/\sqrt{n!}
```

comes from an interior Weyl unitary and has exactly vacuum exterior laws. The operator $`Q_h^2`$ connects the vacuum to the normalized two-particle vector $`f^{\otimes2}`$ with matrix element $`c^2/\sqrt2`$. Changing the sign of the latter component reverses the order-$`t^2`$ interference. All other changed matrix elements first enter at order four since this quadratic operator changes particle number by zero or two. Thus

```math
\langle V\psi_t,Q_h^2 V\psi_t\rangle=\tfrac12+2c^2t^2+O(t^4).
```

The series is absolutely convergent on these vectors. The new vector fails the original state test for sufficiently small nonzero $`t`$. In particular a prescription required to be invariant under all automorphisms of the bare data cannot choose this particular family on the nose. This does not exclude a reconstruction up to unitary equivalence.
