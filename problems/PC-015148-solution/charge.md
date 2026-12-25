# Three energy scales at half filling

Use the conventions in [the main derivation](proof.md). In particular $`E`$ is the bare $`0\to1`$ spacing, $`w`$ the photon energy and $`g`$ a **single** zero-to-first matrix element. Only the selected excess electric mode is switched on. First I compute the leading charge curvature even though the uniform mode cannot split the many-body multiplet at fixed charge. I then relax spatial uniformity. The last section gives scales tied to the field normalization of the proposed photonic crystal.

## 1. The uniform mode has a nonzero fourth-order charge response

Let $`\mathcal E_K`$ be the energy of the continuation of the filled sea with $`K`$ of the $`M`$ zero orbitals occupied, at a finite symmetric Landau cutoff. Fix $`1\le K<M`$. With the bare orbital parameters held fixed, the change in its second difference is

```math
\boxed{\displaystyle
\delta(\mathcal E_{K+1}-2\mathcal E_K+\mathcal E_{K-1})
=g^4\frac{w-E}{E(E+w)^3}+O(g^6).}
```

This is **even** under helicity reversal. For $`w<E`$ the contribution is negative, not a positive incompressibility gap. At $`w=E`$ this coefficient vanishes. There is no photon resonance in the ground-state denominators used here. The result concerns the specific linear-vertex Hamiltonian, with no added charge-dependent diamagnetic or electrostatic energy. It is at fixed $`M`$ and cutoff as $`g\to0`$. The coefficient itself is cutoff-independent.

### Calculation

Resolve the ground degeneracy by fixing the number of electrons in each copy $`j`$. Each of these operators commutes with the Hamiltonian, and there is only one ground determinant $`F`$ in the resulting block. Subtract its electronic energy. Write $`V=a^\dagger T_s+aT_s^\dagger`$ without the coupling, $`R`$ for the inverse of the positive unperturbed excitation Hamiltonian on the complement of the ground state in this block, extended by zero at the ground state, and $`\psi=|F,0_{\rm ph}\rangle`$. The fourth-order coefficient is

```math
-\langle VRVRVRV\rangle+\langle VRV\rangle\langle VR^2V\rangle,
\qquad \langle O\rangle=\langle\psi,O\psi\rangle .
```

For example, solve the eigenvector equation recursively in intermediate normalization. The first two orthogonal corrections are $`-RV\psi`$ and $`RVRV\psi`$. The third is $`-RVRVRV\psi+\langle VRV\rangle R^2V\psi`$, which gives the formula. Odd powers vanish by photon parity.

Each hop changes the sum of absolute Landau indices in its copy by $`+1`$ or $`-1`$. Four hops returning to $`F`$ can therefore involve at most two copies. The one-copy terms are affine in $`K`$. For two distinct copies consider excitations of energies $`u_i,u_j`$ created from the ground by emission within the two copies. Put $`d_i=w+u_i`$, $`d_j=w+u_j`$ and suppress the squared moduli of the two matrix elements which multiply the formulas below. The two possible orders reach the same two-photon state and add coherently because the fermionic bilinears on different copies commute. Their term and the corresponding product term are

```math
-\frac{2(d_i^{-1}+d_j^{-1})^2}{d_i+d_j}
+\frac1{d_i^2d_j}+\frac1{d_id_j^2}
=-\frac1{d_i^2d_j}-\frac1{d_id_j^2}.
```

There is also a zero-photon intermediate state with the excitation in $`i`$ made by emission and the one in $`j`$ by **absorption** from the photon created on $`i`$. If the latter electronic excitation costs $`u'_j`$, this ordered term is

```math
-\frac{1}{d_i^2(u_i+u'_j)}.
```

The reversed assignment changes the absolute-index increments in each copy and gives an orthogonal state. These exhaust the two-copy terms. After two hops, an excitation confined to one copy cannot instead have been made using two distinct copies, since neither hop is diagonal.

At positive emission helicity the only occupation-dependent emission from a ground copy is $`0\to1`$ on a filled zero orbital. The only occupation-dependent absorption is $`-1\to0`$ on a vacant one. Both have unit matrix element in modulus and cost $`E`$. All other allowed transitions out of a ground copy are independent of this occupation. Terms using at most one occupation-dependent factor are affine in $`K`$ after summing over copies. For $`d=E+w`$ the remaining polynomial is

```math
-\binom K2\frac{2}{d^3}-\frac{K(M-K)}{2E d^2}.
```

Taking its second difference proves the result. For negative emission helicity the same accounting interchanges filled and vacant zero orbitals, leaving that second difference unchanged. This charge-sector energy is compatible with exact degeneracy **within** each zero-shell multiplet.

## 2. What a nonuniform mode can split

Now prescribe a real in-plane envelope $`f(\mathbf r)`$ multiplying the circular vector potential. The helicity is constant and $`f`$ is bounded and smooth on the lattice scale. The number $`g`$ sets the amplitude at $`f=1`$. We neglect intervalley scattering and continue to use a continuum Dirac vertex. A spatially modulated cavity can reconstruct Landau levels in other settings too, for instance in [Zhu and Chen's two-dimensional electron gas](https://arxiv.org/abs/2610.12956). Here the filled Dirac sea, the two helicities and the zeroth level are essential.

Let $`P_m`$ be the oscillator projector for index $`m\ge0`$, including the guiding centres and acting on scalar orbitals. To order $`g^2`$, up to an occupation-independent scalar, the projected many-electron Hamiltonian on the zero shell is

```math
-s g^2\sum_{\alpha=1}^4 c_{0,\alpha}^\dagger A_f c_{0,\alpha},
\qquad
A_f=P_0 f\left(\sum_{m\ge0}\frac{P_m}{w+E\sqrt{m+1}}\right)f P_0,\qquad s=\pm1.
```

Here $`\alpha`$ labels spin and valley, and the operators in each bilinear are vectors over guiding centres. At cutoff $`R`$ stop the sum at $`m=R-1`$. For $`s=+`$ emission annihilates the lower spinor component and creates the upper one. The only possible process involving zero is emission from zero into an empty positive level $`m+1`$ followed by its return. This gives the displayed negative sign by the intermediate-state denominator. For $`s=-`$ the allowed emission is from a filled negative level into zero. The vacancy operator is $`1-c^\dagger c`$ with indices transposed, giving the positive sign after removing the constant. With a real envelope the two overlap matrices are adjoints. All sea-to-positive processes are common to every configuration. Two hops cannot give a two-body operator here because a zero-to-zero vertex vanishes and one high-level particle or hole must be contracted. The oscillator resolvent converges in norm. In particular

```math
0\le A_f\le \|f\|_\infty^2 P_0/(E+w).
```

Thus the induced **orbital** bandwidth is at most $`g^2\|f\|_\infty^2/(E+w)`$ through this order. Each resulting one-electron orbital still carries four identical flavours. A change of guiding-centre energies can remove the large flat-shell degeneracy even when there is no microscopic spin or valley splitting. The full $`U(M)`$ proof in the uniform case does not apply to this envelope.

### A solvable profile

Take $`f=1+\eta\cos(Qx)`$, $`0\le\eta\le1`$, $`Q>0`$, on a bulk plane in Landau gauge. Set $`z=Q^2 l^2/2`$ and $`\theta=QX`$ at guiding centre $`X`$. The eigenvalue of $`A_f`$ is

```math
a(\theta)=\frac{1+2\eta e^{-z/2}\cos\theta}{E+w}
+\frac{\eta^2}{2}(F_++F_-\cos 2\theta),
\qquad
F_\pm=e^{-z}\sum_{m\ge0}\frac{(\pm z)^m}{m!(w+E\sqrt{m+1})}.
```

Indeed the oscillator overlap for $`e^{iQ x}`$ is $`e^{i\theta-z/2}(i\sqrt z)^m/\sqrt{m!}`$ by normal ordering. The real cosine introduces $`\cos(\theta+m\pi/2)`$. Square it and include the uniform term to obtain the expression.

For the infinite sum $`0<F_-\le e^{-z}/(w+E)`$. To see this, $`1/(w+E\sqrt{m+1})`$ is a positive mixture of $`e^{-vm}`$ with total mass $`1/(w+E)`$. Use the Laplace integral in $`w+E\sqrt{m+1}`$ and the Gaussian identity

```math
e^{-c\sqrt{\lambda}}=\frac{c}{2\sqrt{\pi}}\int_0^\infty v^{-3/2} e^{-\lambda v-c^2/(4v)}\,dv
\qquad(c,\lambda>0).
```

The alternating exponential series inside the mixture sums to $`e^{-z e^{-v}}`$. This bound makes $`a`$ nondecreasing in $`\cos\theta`$, so the range over a full modulation period, in energy units, is

```math
\boxed{\displaystyle {\rm bandwidth}^{(2)}=
\frac{4\eta e^{-Q^2 l^2/4}g^2}{E+w}.}
```

For a finite sample one takes the range over its available guiding centres. If $`Q=0`$ exactly, $`f`$ is constant and the width is zero. The formula for $`Q>0`$ assumes the sample spans the modulation. This is an in-plane profile calculation, not a claim that this modulation is present in the stated photonic crystal.

## 3. Coupling from the field normalization

[Tay et al., p. 11, Supplementary Section 6 and Fig. 7](https://arxiv.org/pdf/2410.21171) give a peak circular vacuum field for the one-dimensional photonic crystal of about $`1.35\times10^{-4}/\sqrt S`$ V/m, with cavity area $`S`$ in square metres. Taking it as the amplitude of the normalized circular vector, our single-transition matrix element is $`g=e v_F |\mathcal E_{\rm vac}|/(2\pi f_{\rm cav})`$. Use $`f_{\rm cav}=0.42`$ THz as before. The field label in the source need not be the sign of **emission** in our convention. The signs below are for $`T_+`$, with the main derivation specifying the helicity interchange.

At $`B=0.2`$ T let the active graphene contain 5,000 flux quanta and, for illustration, cover all $`S=103.39`$ square micrometres at the antinode. This gives $`13.28`$ V/m, $`g\simeq0.00503`$ meV and $`\sqrt{M/2}\,g\simeq0.503`$ meV. The choice of lateral area and complete filling factor of the mode is illustrative. It is not a measured mode area. If the graphene covers only a fraction of the area, the squared collective element scales with that fraction at fixed field normalization. Use the actual in-plane overlap for a patterned field.

| Leading contribution | $`g=0.001`$ meV | Field-normalized illustration |
|---|---:|---:|
| Uniform, fixed-charge zero-shell splitting | 0 | 0 |
| Uniform, common zero chemical potential (meV) | $`-5.57\times10^{-8}`$ | $`-1.41\times10^{-6}`$ |
| Uniform, A bright line (meV) | $`-0.000557`$ | $`-0.0141`$ |
| Uniform, B bright line (meV) | $`+0.000690`$ | $`+0.0175`$ |
| Uniform, charge curvature (meV) | $`-1.54\times10^{-16}`$ | $`-9.87\times10^{-14}`$ |
| Separate profile example with $`\eta=0.2,\ Ql=1`$, orbital width (meV) | $`3.47\times10^{-8}`$ | $`8.78\times10^{-7}`$ |

For the profile row the modulation is a separate test at the same nominal $`g`$, without normalizing a new Maxwell eigenmode. Even the bright line shifts in this estimate are below the quoted meV broadening. The orbital and charge effects are much smaller than $`2\mu_B B`$ or a typical Coulomb scale. These perturbative estimates do not include a change in a pre-existing interaction gap or electrostatic environment. They separate a possible optical signature from a direct splitting of the flavours.

[charge.py](charge.py) evaluates the fourth coefficient by applying the full Fock vertex twice, without sorting paths by copy. The checks include both helicities, all zero occupations, four cutoffs and five energy ratios. The profile check integrates the oscillator wave functions using Gauss–Hermite quadrature and compares 520 guiding-centre values and eight full widths. It also reproduces the table.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
