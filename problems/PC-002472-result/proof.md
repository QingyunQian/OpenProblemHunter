# Bell fidelity for static sources in a regulated scalar proxy with an absolute-value lapse

A restricted scalar proxy with static, regulated sources. The question for nonperturbative quantum gravity remains open.

I obtain Bell fidelity above 0.998 for the stipulated positive-lapse proxy. Relative to the linear forced-field solution, the additional result controls the absolute-value continuation over the holding time and quantifies which-path loss. This is a partial result within the model.

## Theory and laboratory protocol

Work in units $`c=\hbar=1`$. Use a dynamical conformal metric $`ds^2=(1+g\Phi)^2(-dt^2+d\mathbf x^2)`$ with scalar action $`\int[(\partial_t\Phi)^2-|\nabla\Phi|^2]\,d^4x/2`$, $`g^2=4\pi G`$. Equivalently the action for the conformal factor has coefficient $`1/(8\pi G)`$. Matter measures proper time. Define the finite-resolution version by using $`\Phi(f_x)`$ in the metric measured at $`x`$, where $`f_x`$ is uniform probability density on the unit ball there. The lapse for a static clock is **the absolute value** $`|1+g\Phi(f_x)|`$ even beyond the positive conformal-factor chart. This last prescription defines the large-field continuation of the regulated theory, not a claim of equivalence to classical evolution through degenerate metrics. The weak static field equation is $`\Delta\Phi=g\,\rho`$ for smeared mass density $`\rho`$, giving the Newton potential with the stated sign.

Take two unit rest masses, with orthogonal trapped alternatives centered respectively at $`(0,4)`$ and $`(10,14)`$ along the same axis. Each ordered pair here lists two scalar positions. Hindering motion by ideal local traps removes recoil and tunneling. At time zero prepare equal positive superpositions on both sides and the free massless vacuum. Hold for time $`T`$ and read path qubits, with local trap phases undone. No direct pair term is included. In branch $`b=(i,j)`$ the Hamiltonian is exactly

```math
H_b=d\Gamma(|k|)+\sum_{x\in b}|1+g\Phi(f_x)|,
```

where $`x\in b`$ denotes the two selected centers. This defines only the stipulated static-probe sector at fixed resolution. There is no series truncation of this Hamiltonian.

Write $`d\mu=d^3k/(2\pi)^3`$, $`\omega=|k|`$, $`f`$ for the centered profile, with Fourier transform $`3(\sin\omega-\omega\cos\omega)/\omega^3`$. The field is the creation plus annihilation operator with mode function $`\widehat f_x/\sqrt{2\omega}`$. Its norm on a vector is bounded by a constant times the form norm of the free Hamiltonian by the annihilation bound and CCR, since $`\widehat f/\omega`$ and $`\widehat f/\sqrt\omega`$ are square integrable. The absolute lapse has the same vector norm as the signed one and hence also relative operator bound zero. Both Hamiltonians are self-adjoint on the free domain, so the comparison below is between actual unitary evolutions.

## Exact comparison dynamics

Replace absolute values temporarily by signed factors. Put $`F_b=\sum_{x\in b}f_x`$. Up to the common rest phase the branch becomes a coherent state of amplitude

```math
z_b=-g\widehat F_b(1-e^{-i\omega T})/(\sqrt2\,\omega^{3/2})
```

times the phase $`e^{i\theta_b}`$ with

```math
\theta_b=\tfrac12 g^2\int|\widehat F_b|^2(\omega T-\sin\omega T)\omega^{-3}\,d\mu .
```

These formulas follow by completing the oscillator square with an infrared cutoff and then taking the cutoff to zero. The displayed integrals converge at finite time and the cutoff interactions converge in relative operator norm. Equivalently the first two Magnus terms suffice because the field commutator is central. The overlap has no extra phase by $`k\mapsto-k`$ symmetry. Thus the comparison density matrix has entries $`e^{i(\theta_b-\theta_c)}e^{-D_{bc}}/4`$ with $`D_{bc}=\|z_b-z_c\|^2/2`$.

For $`T>16`$ the sine term contributes exactly a common phase. The spatial kernel of $`\sin(\omega T)/\omega^3`$ is $`1/(4\pi)`$ for separation $`r<T`$, by radial integration of $`\sin(kT)\operatorname{sinc}(kr)/k`$ (insert an Abel factor first). All pairs of source points have separation at most 16. The kernel of $`\omega^{-2}`$ is $`1/(4\pi r)`$. Applying the mean value property twice to the disjoint balls and dropping common self energies gives $`\theta_b=GT/r_b+\mathrm{const}`$. Thus the controlled phase is

```math
GT(1/10+1/10-1/14-1/6)=-4GT/105 .
```

Choose $`g=1/100`$ and $`T=105\pi/(4G)`$. The ideal vector with entries $`e^{iGT/r_b}/2`$ is maximally entangled since its two amplitude rows are orthogonal and of equal length.

For a uniform decoherence estimate use $`|\widehat F_b-\widehat F_c|\le\min(8\omega,4)|\widehat f|`$ and $`|\widehat f|\le\min(1,6/\omega^2)`$. The first estimate uses both displacements and cancellation of total charge. Then

```math
D_{bc}\le g^2\int|\widehat F_b-\widehat F_c|^2\omega^{-3}\,d\mu
\le g^2(32+144)/(2\pi^2)<10g^2 .
```

Consequently the fidelity (expectation of the ideal projector) is at least $`1-10g^2`$ for the signed model.

## Controlling the true clock coupling

The same profile bounds split at one give $`B=\int|\widehat f|^2\omega^{-2}d\mu\le13/(2\pi^2)<1`$ and vacuum variance $`\sigma^2=\int|\widehat f|^2/(2\omega)d\mu\le18.5/(4\pi^2)<1`$. At every intermediate time the signed evolution gives a normal law for $`Y=1+g\Phi(f_x)`$ with variance $`g^2\sigma^2`$ and mean at least $`1-4g^2B>1/2`$, by inserting the amplitude above. The probability of $`Y<0`$ is at most $`e^{-1/(8g^2)}`$. On this event $`|Y|\le|Y-\mathbb E Y|`$. Cauchy–Schwarz and the centered fourth moment therefore give

```math
\|(|Y|-Y)|z_b(t)\rangle\|\le 2\cdot3^{1/4}g e^{-1/(32g^2)} .
```

Duhamel's formula on the common domain bounds the difference of the joint final vectors by $`4\cdot3^{1/4}gT e^{-1/(32g^2)}`$, using orthogonality of the branch labels. Twice this costs less than $`10^{-6}`$ in the projector expectation. This establishes the claimed strict bound for the absolute-lapse theory. Every separable two-qubit state has fidelity at most $`1/2`$ with the target, by its Schmidt coefficients.

## Local mediation

The field algebra is local at the scale of the probe balls. In particular $`[\Phi(f),\Pi(h)]=i\int f h`$ and $`[\Phi(t,f),\Phi(0,h)]=-i\langle f,\sin(\omega t)h/\omega\rangle`$ for the free evolution. The latter kernel has light-cone support before smearing. The time integral of this commutator supplies the cross phase in the signed calculation. The incompatible observables are the conformal field and its momentum, with free propagation between interaction regions. The absolute-value coupling is a function of the same local field. The comparison shows that its large-field modification cannot erase the witness. The result uses a scalar metric, ideal branch control and a finite resolution, without quantizing the traps or introducing a nonlocal Newton pair Hamiltonian.

## Context and sources

I use the scalar metric framework of gr-qc/0611021 and the forced-field method exemplified by arXiv:2211.09441. The question comes from the review arXiv:2410.07262. My calculation specifies the regulator and the continuation of the proper-time coupling, and controls that continuation and vacuum which-path information at a fixed entangling time. No prior Commons submission was found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2472) · [arXiv 2410.07262](https://arxiv.org/abs/2410.07262) · [arXiv gr-qc/0611021](https://arxiv.org/abs/gr-qc/0611021) · [arXiv 2211.09441](https://arxiv.org/abs/2211.09441)

## Forced-field baseline and scope

The signed-lapse dynamics are a free scalar field driven by classical branch sources. The field commutator is central, so the same displacement and phase method as in [arXiv:2211.09441](https://arxiv.org/abs/2211.09441) applies. The extra step here is an explicit comparison to the absolute-value lapse for smeared probes, over a chosen inverse-square holding time, alongside the overlap loss in the four-branch fidelity. At $g=1/100$ the tail factor in the vector bound is $e^{-312.5}$ **before** its time and coupling prefactor. The stipulated absolute value is the only nonlinear change to the forced model. The comparison is exact for the specified regulated Hamiltonian. It does not furnish a calculation in the nonperturbative quantum-gravity frameworks envisaged in [arXiv:2410.07262](https://arxiv.org/abs/2410.07262).
