# Dispersive chiral exchange with unequal Landau spacings

Consider one lossless circular mode in its vacuum. The result below is through second order in its vector-potential amplitude. First I specify a lattice completion to fix the quadratic coupling and then give the Dirac Landau matrix elements and the filled-shell reduction. The static perpendicular field is included before eliminating any light.

## Vacuum term and units

Use SI minimal coupling $`\boldsymbol\pi=-i\hbar\nabla+e\mathbf A_B`$ with $`e>0`$, $`B>0`$, and write

```math
\mathbf A_{\rm cav}=A_0(\mathbf e_h a+\mathbf e_h^*a^\dagger),\quad
 \mathbf e_h=(\hat x+i h\hat y)/\sqrt2,\quad h=\pm1,\quad
 W=\hbar\omega,\quad g=e v_F A_0 .
```

This defines helicity by the **annihilation** coefficient. For an inhomogeneous mode replace $`A_0\mathbf e_h`$ by its complex mode function. Use nearest-neighbor graphene hopping $`H_t(B)`$ including the static Peierls phases. For each directed hopping matrix element $`t_{ij}(B)`$ multiply by

```math
\exp[-i(\zeta_{ij}a+\zeta_{ij}^*a^\dagger)],\qquad
 \zeta_{ij}=\frac e\hbar \int_j^i A_0\mathbf e_h\cdot d\mathbf r .
```

The one-photon creation matrix and vacuum quadratic matrix on that link are

```math
M_{ij}=-i\zeta_{ij}^*t_{ij}(B),\qquad
 D_{ij}=-|\zeta_{ij}|^2 t_{ij}(B)/2.
```

Both matrices are transformed to the static electronic eigenbasis by the same unitary transformation. This also specifies a full finite tight-binding prescription when edges, additional magnetic subbands or a varying cavity profile matter. For a uniform circular field and equal bond length $`a_{\rm cc}`$,

```math
D=-\eta^2 H_t(B)/4,\qquad \eta=e A_0 a_{\rm cc}/\hbar .
```

Indeed the squared projection on each bond has the same factor $`1/2`$. This diamagnetic contribution is helicity even. It multiplies kinetic energies only. A strictly linear continuum Dirac Hamiltonian has zero bare second derivative with respect to $`\mathbf A`$. Adding a free-electron $`e^2 A^2/(2m)`$ there would implement a different microscopic model. Use the link formulas for both $`M`$ and $`D`$ for lattice accuracy. In displaying the low-energy formulas one can keep the indicated hopping contribution $`D`$ separately, but retaining this small term alone does not retain every lattice correction to the linear vertex.

## Chiral vertex

Use valleys $`\tau=\pm1`$ with $`H_\tau=v_F(\tau\sigma_x\pi_x+\sigma_y\pi_y)`$ in sublattice order $`A,B`$. Put

```math
b=\ell_B(\pi_x-i\pi_y)/(\sqrt2\hbar),\quad
 \ell_B=\sqrt{\hbar/(eB)},\quad E_B=\sqrt2\hbar v_F/\ell_B.
```

Then $`[b,b^\dagger]=1`$. The LL index $`n\in\mathbb Z`$ has kinetic energy $`E_n=\operatorname{sgn}(n)\sqrt{|n|}E_B`$. With $`m=|n|>0`$, $`s=\operatorname{sgn}(n)`$, its two normalized spinor components $`(u,v)`$ are

```math
\chi_{+n}=(|m-1\rangle,s|m\rangle)/\sqrt2,\qquad
 \chi_{-n}=(|m\rangle,-s|m-1\rangle)/\sqrt2 .
```

Here the first sign labels the valley. At zero use $`(0,|0\rangle)`$ and $`(|0\rangle,0)`$ respectively. Include the guiding center and physical spin in each orbital index. For a uniform smooth cavity mode the virtual emission vertex is the identity on spin and guiding center and conserves valley. Within each block,

```math
M_{ij}=\frac g{\sqrt2}
  \big[(\tau-h)\langle u_i|v_j\rangle+
       (\tau+h)\langle v_i|u_j\rangle\big].
```

This follows by differentiating $`H_\tau`$ along $`\mathbf e_h^*`$. Emission requires $`|n_i|=|n_j|-h`$. The squared magnitude is $`g^2/2`$ between nonzero levels and $`g^2`$ on an allowed zero-level leg. Both signs of each nonzero index are needed. For a smooth varying profile insert its complex-conjugate spatial factor in each oscillator overlap, with guiding-center labels restored. In particular an exactly uniform mode does not probe the finite-wave-vector density form factor of an isolated LL.

## Eliminating one virtual photon

Let $`\varepsilon_i`$ include any diagonal bare Zeeman term, $`\Delta_{ij}=W+\varepsilon_i-\varepsilon_j`$, $`R_{ij}=M_{ij}/\Delta_{ij}`$ for coupled entries, and $`\widehat C=\sum C_{ij}c_i^\dagger c_j`$. In the vacuum subspace the induced operator is

```math
H_{\rm vac}^{(2)}
 =\widehat D-\tfrac12(\widehat R^\dagger\widehat M+\widehat M^\dagger\widehat R).
```

In fact $`a^\dagger\widehat R-a\widehat R^\dagger`$ has commutator with the unperturbed Hamiltonian equal to minus the linear coupling. Half the commutator with the linear coupling, sandwiched between vacuum states, gives the displayed result. Equivalently each process has the Hermitian mean of the incoming and outgoing energy denominators. For the full static many-electron problem, including Coulomb interactions if desired, replace the second term between exact electronic states $`I,J`$ by

```math
-\frac12\sum_L\langle I|\widehat M^\dagger|L\rangle
 \langle L|\widehat M|J\rangle
 \left[\frac1{W+E_L-E_I}+\frac1{W+E_L-E_J}\right].
```

The finite lattice fixes the remote states in this expression. A cutoff in a continuum sea must be handled consistently for both the reference and the state of interest.

Explicitly set

```math
C_{ij,kl}=\frac{M_{ij}^*M_{kl}}2
              (\Delta_{ij}^{-1}+\Delta_{kl}^{-1}).
```

For an independent-electron reference the electronic operator becomes

```math
\widehat D-\sum_{ijl}C_{ij,il}c_j^\dagger c_l
 +\sum_{ijkl}C_{ij,kl}c_j^\dagger c_k^\dagger c_i c_l .
```

The last term is the exchange interaction. It follows directly from the fermion anticommutator, so it includes the required pair antisymmetry. Each photon vertex preserves its own spin and valley, but the two vertices can act on different flavors or guiding centers. A spin-only Zeeman splitting common to all orbital levels cancels inside each denominator. Neither a bare Coulomb matrix element nor a Zeeman energy should be counted again as a vacuum shift.

## Filled levels

For a determinant with occupation set $`F`$, a uniform mode has zero diagonal linear vertex. Pauli exclusion then gives

```math
\delta E(F)=\sum_{j\in F}D_{jj}-
   \sum_{j\in F,\ i\notin F}\frac{|M_{ij}|^2}{W+\varepsilon_i-\varepsilon_j}.
```

In a degenerate many-body subspace the full preceding operator must be diagonalized. Upon completely filling an empty shell $`L`$, the change is its $`D`$ trace, minus the outgoing sum from $`L`$ to remaining empty levels, **plus** the previously allowed sum from $`F`$ into $`L`$. The last term is the removed virtual channel. For a fixed filled background with all other shells inert, the projected correction is a constant on the filled shell. In a single active LL the uniform vertex cannot act entirely within the level, so there is no direct uniform-mode intralevel pair scattering at this order.

For example start with all negative levels filled, zero and positive levels empty. Per newly filled zero orbital, the Dirac result is

```math
\delta E_{\rm add}(0)=h\,g^2/(W+E_B).
```

At $`h=+1`$ the $`-1\to0`$ process is blocked, at $`h=-1`$ the $`0\to1`$ process opens. The hopping vacuum contribution vanishes on the Dirac zero mode. Multiply by the number of filled guiding centers and spin/valley flavors for the shell. Thus a helicity-odd chemical-potential shift can coexist with **no** spin or valley splitting of the zero level in the stated approximation. As another example, for filling $`+1`$ on top of the filled zero level and negative sea, the per-orbital correction is

```math
D_{11}+
 \begin{cases}
  g^2/[2(W+(1+\sqrt2)E_B)] & h=+1,\\
  g^2/(W+E_B)-g^2/[2(W+(\sqrt2-1)E_B)] & h=-1 .
 \end{cases}
```

Here $`+1\to0`$ is blocked, $`-2\to+1`$ can be lost, and for opposite helicity the new outgoing leg reaches $`+2`$. Subtracting the two shell increments gives the corresponding correction to a difference of addition energies. A neutral optical transition can require the pair matrix elements as well.

At $`0.2`$ T and $`v_F=10^6`$ m/s, $`E_B`$ is about $`16`$ meV. The illustrative choice $`W=1.32 E_B`$ gives zero-shell increments $`\pm0.43103448\,g^2/E_B`$. The [check](check.py) constructs both valley blocks, checks occupation subtraction, and compares a two-fermion vacuum block with a direct unitary transformation. Halving the coupling reduces the residual by about sixteen as expected for fourth-order vacuum errors.

All virtual formulas require detunings large compared with the relevant matrix elements, including collective enhancements. Near a real transition keep the resonant photon and electronic states together. The result is the mode contribution at fixed static field. For an environmental shift between two optical setups one subtracts their respective vacuum contributions at that same field. A device-specific gap also requires the actual mode amplitudes, profiles and occupancy.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
