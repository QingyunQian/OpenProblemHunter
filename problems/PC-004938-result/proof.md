# Displacement-postselected Green functions and second-order reconstruction of the occupied frame

Fixed nuclear coordinates on the support of the marginal. The Green-function identity is exact. The orbital construction uses a stable occupied subspace, with an explicit harmonic independent-electron expansion and a separate density-inversion route for an interacting crystal.

Insert the displacement projector before taking the equal-time limit and divide by its expectation. The resulting normalized two-insertion response contains a subtraction missed by a phonon-averaged propagator. I give the single- and two-phonon resolvents, the occupied and empty blocks through second order and a specified polar gauge for the KS orbitals.

## The missing insertion

Use a finite supercell, fixed particle number and a phonon basis with rigid translations removed. Work at a nondegenerate ground pole, with $`\hbar=1`$. The conditioning identity itself does not require an electronic band gap. Let $`\Pi_U=\delta(\hat U-U)`$, understood first as a cell projection divided by cell volume. In a one-particle basis define

```math
G^<_{ab}(t,t';U)=i\langle c_b^\dagger(t')\Pi_U(0)c_a(t)\rangle,\qquad Z(U)=\langle\Pi_U\rangle.
```

Equal-time operators on different sectors commute. Consequently

```math
\gamma_{ab}(U)=-i G^<_{ab}(0,0;U)/Z(U)=\langle\Phi_U|c_b^\dagger c_a|\Phi_U\rangle.
```

The spatial diagonal, summed over spin, is the conditional density. One can compute numerator and denominator using $`\Pi_U=\int e^{ip\cdot(\hat U-U)}d p/(2\pi)^s`$ for $`s`$ real modes. Equivalently take the ground residue $`\mathcal R`$ of the coupled resolvent $`(z-H)^{-1}`$, sandwich it between coordinate kets and trace over electrons with $`c_b^\dagger c_a`$ or identity. This fixes the order of conditioning. Integrating the numerator first would give only $`\int Z\gamma`$.

For a perturbation $`H=H_0+\lambda V+\lambda^2 W`$ use the contour integral of

```math
R_0,\quad R_0 V R_0,\quad R_0 W R_0+R_0 V R_0 V R_0,\qquad R_0=(z-H_0)^{-1}
```

around the isolated pole, each divided on integration by $`2\pi i`$. Call the resulting projected traces $`N_j,Z_j`$. Then

```math
\gamma_0=N_0/Z_0,\quad\gamma_1=(N_1-Z_1\gamma_0)/Z_0,\qquad
\gamma_2=(N_2-Z_1\gamma_1-Z_2\gamma_0)/Z_0.
```

These are Taylor coefficients without factorials. In particular the second insertion has a disconnected subtraction. This formula also works with a correlated electronic reference. For a literal coordinate jet at finite coupling apply the identical quotient rule to the Taylor series of the two coordinate kernels along $`U=U_0+t h`$, then polarize in $`h`$. This distinction matters because quadratic phonon order contains a coordinate-independent contraction.

## Resolvents in harmonic variables

Take a band determinant $`|0_e\rangle`$ times the oscillator vacuum as reference $`|0\rangle`$ and write $`x_\mu=U_\mu/\ell_\mu=b_\mu+b_\mu^\dagger`$ with zero-point length $`\ell_\mu`$. Use $`V=\sum g^\mu x_\mu`$ with one-body $`g^\mu`$ and $`W`$ a quadratic displacement vertex including any Taylor factor. Scale the vertices by $`\lambda`$ and $`\lambda^2`$. On the vacuum the insertion series now has polynomial degree at most two after dividing out the nuclear vacuum density. No adiabatic replacement of the propagator is made.

Here are explicit instructions for the off-diagonal projector. Label excited electron determinants and harmonic occupations by $`l=(D,\nu)`$, $`d_l=E_D-E_{0_e}+\nu\cdot\omega>0`$, and let $`r_\nu(U)=\langle U|\nu\rangle/\langle U|0_{\rm ph}\rangle`$. In intermediate normalization the ground residue applied to $`|0\rangle`$, divided by its reference overlap, gives the coefficients

```math
a_l=-V_{l0}/d_l,\qquad b_l=-\left(W_{l0}+\sum_{j\ne0}V_{lj}a_j\right)/d_l\quad(l\ne0).
```

Here $`V_{00}=0`$ by oscillator parity. These equations also follow by matching the two lowest orders of the eigenvalue equation. The only $`r_\nu`$ needed are $`1,x_\mu,x_\mu x_\kappa`$ for distinct indices and $`(x_\mu^2-1)/\sqrt2`$. Thus repeated insertions include both the zero-phonon intermediate return and the displaced two-phonon polynomial.

For $`i`$ occupied and $`a`$ empty take the signed single $`D=c_a^\dagger c_i|0_e\rangle`$. Define

```math
T_{ai}=\sum_\nu a_{D,\nu}r_\nu=-\sum_\mu \frac{g^\mu_{ai}x_\mu}{\epsilon_a-\epsilon_i+\omega_\mu},\quad
S_{ai}=\sum_\nu b_{D,\nu}r_\nu-T_{ai}\sum_{\nu\ne0}a_{0_e,\nu}r_\nu.
```

The subtraction divides by the electronic reference amplitude at the **same** $`U`$. In the order occupied, empty one obtains

```math
\gamma(U)=
\begin{pmatrix}I-\lambda^2 T^\dagger T&\lambda T^\dagger+\lambda^2 S^\dagger\\
\lambda T+\lambda^2 S&\lambda^2 TT^\dagger\end{pmatrix}+O(\lambda^3).
```

Indeed after dividing out the reference amplitude the first-order vector contains only singles. A second-order double has zero one-body matrix element against the reference. The singles squared give particles and holes with the indicated Gram matrices, including the state normalization. This proves idempotence through this order for the one-body linear vertex, even if the conditional many-electron state develops double excitations. In particular it constructs an auxiliary determinant with the same conditional density and the emission denominator of the first-order EF response. The $`W`$ term and the iterated $`V`$ term have been kept distinct.

## KS prescription and gauge

For a given conditional KS operator $`h_0+\lambda h_1+\lambda^2h_2`$, including any geometric potential prescribed by the chosen functional, the same contour expansion around the **occupied cluster** yields $`P_0,P_1,P_2`$. For a correlated calculation using a local KS inverse instead, let $`\mathcal L(v)`$ be the first contour term with insertion $`v`$ and $`\mathcal B(v,v)`$ the two-insertion term. With $`\mathcal D`$ the spatial spin-summed diagonal and additive constants fixed, solve

```math
\mathcal D\mathcal L(v_1)=n_1,\qquad
\mathcal D\mathcal L(v_2)=n_2-\mathcal D\mathcal B(v_1,v_1),\qquad n_j=\mathcal D\gamma_j.
```

Known geometric contributions at each order are moved to the right as appropriate, retaining the **total** first-order operator in the quadratic term. Under local noninteracting representability and nonsingular response on the gauge-fixed potential space these equations give the unique local-potential branch by the implicit function theorem. For an orbital-dependent functional use its full linearized self-consistency operator and include its quadratic source. Neither the interacting one-body matrix itself nor the density diagonal alone specifies an arbitrary generalized KS operator.

For either projector construction use the empty-occupied blocks $`T=(P_1)_{eo}, S=(P_2)_{eo}`$. Idempotence fixes the diagonal blocks as above. If $`F_0`$ is the original occupied frame the polar frame

```math
F=P F_0(F_0^\dagger P F_0)^{-1/2}=\binom{I-\lambda^2 T^\dagger T/2}{\lambda T+\lambda^2 S}+O(\lambda^3)
```

has positive overlap with the reference and is orthonormal through second order. Thus the response determines orbitals without dividing by splittings inside the occupied cluster. At a band crossing of the occupation boundary this contour requires replacement by a specified occupation prescription.

## Context and sources

I use the conditional density and gauge question of 2502.07439. The construction below starts from the coupled resolvent or a source-inserted lesser function and separates the physical one-body matrix from the auxiliary KS projector. I found no earlier solution for the card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4938) · [arXiv 2502.07439](https://arxiv.org/abs/2502.07439)
