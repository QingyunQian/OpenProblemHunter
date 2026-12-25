# Spin-weighted curvature of multicolor ionization and a phase-switchable molecular spin filter

Oriented, four-centre effective molecule, perturbative single-ion channel. One plus two-photon interference. Explicit input state, detector aperture and spin convention.

I use a chiral effective dipole model with three nonorthogonal transition directions and an axial spin-orbit matrix. For balanced reduced fields, high-color polarization proportional to $`e_z+e_x/2`$ and phase $`\pi/2`$, the two oriented mirror forms give $`P_z=12/13,-4/5`$. A half-turn of the first about lab y instead gives $`-12/13`$. The original orthogonal model is an achiral orientation control. Pure opposite spin at a single polarization is insufficient to establish chirality.

## Channel geometry

Use length-gauge electric dipoles. Fix the molecular frame. For a final bin element $`f`$ and residual ion $`a`$, the amplitudes are matrices from initial to detected spin. Let $`\alpha`$ index a monomial of positive frequency polarization components including its colors, and $`z_\alpha`$ its complex field value. In the long-pulse limit collect all time orderings at the same energy:

```math
T_{af}=\sum_\alpha z_\alpha D_{af,\alpha},\qquad
D^{(2)}_{ji}=\langle f|d_j R(E_g+\hbar\omega_i)d_i+d_i R(E_g+\hbar\omega_j)d_j|g\rangle ,
```

where $`R(E)=(E-H+i0)^{-1}`$ on the intermediate space and $`i,j`$ here include distinct color labels. Use interaction signs consistently or absorb known order phases in $`z`$. Higher orders insert the resolvent at each partial sum. Count identical monomials once, summing distinct ordered terms in the Dyson expansion. Retain only coherent amplitudes leading to the same final channel. Pulse spectra replace the monochromatic products by convolutions.

For input $`\rho`$ define

```math
G_{\alpha\beta}=\sum_a\int_{\rm bin}D_{af,\beta}\rho D_{af,\alpha}^\dagger\,df,\quad
R_s=\sum_{\alpha\beta}z_\alpha^*z_\beta G_{\alpha\beta},\quad
P_l=\mathrm{tr}(\sigma_l R_s)/\mathrm{tr}R_s .
```

Thus the spin Bloch tensors are $`\mathrm{tr}(\boldsymbol\sigma G_{\alpha\beta})`$ including the symmetric and imaginary parts. For a set of equal-weight incoherent input slots the unnormalized Bloch vector is their diagonal sum. Coherent light need not have the same Bloch vector. For a yield-weighted orientation average rotate the spin density to the lab and integrate before normalizing.

The Hermitian two-form is $`\mathcal F_{\alpha\beta}=i(G_{\alpha\beta}-G_{\beta\alpha})`$. Its curvature meaning can be fixed without an adiabatic following assumption. Purify the input, keep orthogonal flags for $`a,f`$, and add the weak outgoing amplitude to a normalized un-ionized vector in an orthogonal sector. In real path coordinates $`t_\alpha`$ the tangent vectors at zero are $`D_\alpha|\sqrt\rho\rangle`$, with the flags understood. For a spin analyzer $`Q`$ first project the outgoing part by $`Q`$ and normalize the enlarged state. Its Berry curvature with connection $`i\langle\Psi|d\Psi\rangle`$ at zero is $`\mathrm{tr}(Q\mathcal F_{\alpha\beta})`$ since both tangents are orthogonal to the initial vector. Subtract the two analyzer curvatures to get a Pauli component. Complex slots have separate real and imaginary tangents. With several photons these are coordinates in amplitude space. On the physical controls pull back using the product rule, so the two-photon signal is not the first derivative in a vanishing fundamental field.

Holding all but one polarization slot contracted, define $`B_l=i\sum_{jk}\epsilon_{ljk} G_{jk}`$ and $`\tau_m=\sum_{il}\epsilon_{mil}\mathrm{tr}(\sigma_i B_l)`$. This gives $`iD^*\times D`$ for a scalar, and the spin torque with the same index order as in the one-photon formula. For different orders use effective Cartesian amplitudes at each order after contraction of the other slots, then retain both off-diagonal blocks in their coherent sum. These geometric torques describe spin selection. They need not equal the mechanical time derivative of the spin operator.

## Geometry, achiral control and common bin

Use four *distinct* centers at the origin, $`(1,0,0),(0,1.2,0),(0,0,1.5\chi)`$ in angstroms, $`\chi=\pm1`$. Their ordered triple product has sign $`\chi`$. Fix the first two bonds along positive lab axes by orientation selection. Reflection in the $`xy`$ plane exchanges molecules and preserves axial spin $`z`$. The geometry fixes an oriented frame. Define $`u_1,u_2,u_3`$ by normalizing the three directed bonds. A projected Hamiltonian can erase this geometric distinction. I first give such an achiral control, then specify a second set of dipole blocks constructed from the bonds.

* Initial orbital $`g`$ has energy zero, $`\rho=I/2`$. The intermediate $`X,Y`$ doublets have Hamiltonian $`2.8 I+0.20\,\tau_y\sigma_z`$ in eV, with $`(\tau_y)_{YX}=i`$. This term respects time reversal by simultaneous complex conjugation of the orbital factor and spin reversal.
* The ion threshold is 3.40 eV. Take a single s continuum with flat energy-normalized couplings in the selected window. In fixed reduced dipole units the nonzero transition blocks and their adjoints are $`d_x(X,g)=1`$, $`d_y(f,Y)=1`$, $`d_z(f,g)=\chi`$, all spin independent. Continuum blocks include the common factor $`1/\sqrt{4\pi}`$ and the same continuum normalization. Reflection transforms these as polar components. All other blocks vanish in the projected model.
* Use the positive-frequency electric field components along $`x,y,z`$ at photon energies $`1.70,2.30,4.00`$ eV respectively, plus their conjugates for real light. Noncollinear beams can realize this locally. The first two phases sum to zero by convention. Detect kinetic energy $`[0.59,0.61]`$ eV in a cone of half-angle $`20^\circ`$ about lab $`+y`$. Use lab $`\sigma_z`$ as spin basis. Take coherent monochromatic rates, or matched narrow envelopes with the sum-frequency envelope proportional to the product of the other two. Thus the angular and spectral factors cancel in the conditional spin.

The reverse ordering vanishes since $`d_y|g\rangle=0`$. The forward resolvent gives

```math
R_{YX}(1.70)=\frac{i(0.20)\sigma_z}{(1.70-2.80)^2-0.20^2}
=i b\sigma_z,\quad b=0.20/1.17
```

in inverse eV. In units with the common dipole factors stripped, let the real product of the low-color couplings times $`b`$ be $`C\cos\theta`$ and the signed interaction amplitude of the high color be $`C e^{i\phi}\sin\theta`$ before the molecular sign. This specifies the amplitude and phase scan, including any minus sign from using $`-dE`$. $`C`$ scales as the square of the low-field scale. No other pair of those photons lands in the bin. The amplitude is

```math
T/C=i\sigma_z\cos\theta+\chi e^{i\phi}I\sin\theta.
```

For example use balanced beams in these reduced units at $`\theta=\pi/4`$. The fixed-$`x`$ reduced slots are $`D_y=i\sigma_z,D_z=\chi I`$, so $`G_{yz}=-i\chi\sigma_z/2`$, $`B_x=\chi\sigma_z`$, $`\tau_y=2\chi`$. Common angular factors have been removed. The incoherent diagonal Bloch vector vanishes. Contraction instead gives

```math
R_s/C^2=(I+\chi\sigma_z\sin(2\theta)\sin\phi)/2.
```

At $`\phi=0`$ spin contrast vanishes, at $`\pm\pi/2`$ it is maximal with opposite signs, and phase randomization removes it. The spin-summed signal is constant on this scan. If the direct path is attenuated by a real factor $`r`$ by tilting its polarization away from $`z`$ with no other active coupling at that energy, replace $`\sin(2\theta)`$ by $`2r\sin\theta\cos\theta/(\cos^2\theta+r^2\sin^2\theta)`$ for nonzero yield.

## Breaking the improper symmetries and testing orientation

The orthogonal control admits reflections normal to x or y. For example the first changes the sign of the x transition and of axial spin z, both compensated by an orbital sign on $`X`$. A half-turn about lab y maps the control with $`\chi=+1`$ onto the opposite one, up to this same choice of orbital sign. Thus its previous interpretation as an enantiomer test is withdrawn.

Keep the spectrum, width of the bin, lab basis, full orientation selection and illumination frequencies. In the chiral model take the ordered polar transition vectors for $`Xg,fY,fg`$ respectively to be
```math
 u=u_1,\qquad v=u_2+\tfrac12 u_1,\qquad w=u_3+u_1 .
```
The axial unit vector in the spin-orbit coupling is $`n=u_1\times u_2`$. These are specified transition moments in the same units, without normalizing the linear combinations. The two versions are related by the xy mirror with the correct axial transformation for $`n`$.

An observable tensor proves that the projected system has lost **all** improper symmetries. In the spin interference between the ordered two-photon path and the direct path, the residue at the first intermediate resonance is proportional to the nonzero rank-one tensor $`n\otimes v\otimes u\otimes w`$. It can be read off by tracing the forward resolvent block times the conjugate direct block against the three Pauli matrices. The reverse ordering has its pole in the other frequency (even on the fixed-sum line its poles are distinct here). This isolates an ordered tensor independent of orbital rephasings and basis changes in the intermediate subspace. Its first factor transforms as an axial vector. A point symmetry must preserve each of its three ordered polar lines. Because they are pairwise nonorthogonal, all three signs must agree. They span space, so only identity and inversion remain. Inversion preserves the axial vector and negates the product of the three polar factors. It is excluded. The mirror pair therefore cannot be related by a proper rotation.

Keep the two low colors along lab x and y. The reverse order still has zero first matrix element. Drive the direct transition with complex vector amplitude proportional to $`e^{i\phi}(e_z+\xi e_x)`$ at fixed z component. For an intensity-normalized tilt divide this vector by $`\sqrt{1+\xi^2}`$ and use the corresponding modified strength. Under a half-turn about lab y the x factor of the first absorption and the axial z factor both reverse, so the two-photon matrix stays $`i\sigma_z`$ in reduced units. The direct amplitude changes differently. Write $`h`$ for the real multiplier of that path. In the two selected mirror orientations $`h=\chi+\xi`$, while the rotated plus form has $`h=-1-\xi`$. Direct multiplication gives
```math
 Y=\cos^2\theta+h^2\sin^2\theta,\qquad
 P_z=\frac{h\sin(2\theta)\sin\phi}{Y},\qquad P_x=P_y=0,
```
for nonzero yield. This also gives the complete phase scan at each tilt. In the x-polarized first slot, the direct x amplitude is now nonzero as well as its z amplitude. The y,z tensor component computed above at zero tilt survives unchanged. At $`\theta=\pi/4,\xi=1/2,\phi=\pi/2`$, the respective pairs $`(Y,P_z)`$ are $`(13/8,12/13),(5/8,-4/5),(13/8,-12/13)`$. At zero tilt a half-turn again mimics the sign reversal for that **one** setting. The tilted test resolves the ambiguity. These predictions condition on orientation, without a claim for an isotropic gas.

## Sensitivity

For the untilted scan and unequal, frequency-dependent complex scalar path envelopes $`U,V`$ multiplying $`i\sigma_z,\chi I`$, the exact answer in this channel becomes $`2\chi\,\mathrm{Im}\int U^*V/(\int |U|^2+\int |V|^2)`$. Cauchy-Schwarz bounds the magnitude by one. If the omitted amplitude has bin-integrated Hilbert norm at most $`\eta<1`$ times the leading purified amplitude, the change in any conditional spin component is at most $`\min(2,4\eta)`$ by the triangle inequality on normalized vectors. The mechanism uses coherent spin filtering with conserved $`\sigma_z`$ in the model. Rejected channels and the remaining molecules must be included for total spin balance.

## Context and sources

The attosecond roadmap asks for an extension of the geometric one-photon analysis. I use the propensity and spin torque conventions of Flores et al. (in particular their Eq. 35b), retain color and pathway indices, and evaluate a coherent cross-order response. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4005) · [arXiv 2604.15085](https://arxiv.org/abs/2604.15085) · [arXiv 2603.02735](https://arxiv.org/abs/2603.02735)
