# What a helicity difference does and does not measure in a chiral superconducting sheet

For the strong drive below, circular light **reduces** both the third and fifth harmonics at equal fluence. At equal peak electric field, one sense of rotation instead **enhances** both harmonics. Reversing the propagation direction by reversing the Zeeman field interchanges the two circular yields. But essentially the same normalized dichroism occurs with no boundary. I find a boundary correction to the yield difference and a still smaller effect from the occupations of the subgap edge levels. Neither effect is needed to get a large contrast.

This is a finite driven Bogoliubov–de Gennes (BdG) calculation. The question supplies no specific density, band, drive convention, geometry or parent dynamics that could fix a universal yield. The constructive point is that a correlation with propagation direction can be strong while the signal is largely of bulk origin.

## 1. Model, conventions and equilibrium checks

Use a square-lattice regularization of a Rashba two-dimensional electron gas, with a real proximity gap pinned to a stiff parent. The lattice dispersion is part of the model at strong field. For length $`a`$, hopping $`t_0`$ and time $`\hbar/t_0`$ as units, set

```math
b(k)=[4-2\cos k_x-2\cos k_y-\mu] I+
          u(\sin k_y\,s_x-\sin k_x\,s_y).
```

Here $`s_i`$ are spin Pauli matrices. In the electron and time-reversed hole basis the Bloch Hamiltonian in temporal gauge is

```math
H(k,A)=
 \begin{pmatrix}
 b(k+A)+B s_z& \Delta I\\
 \Delta I&-b(k-A)+B s_z
 \end{pmatrix}.
```

The dimensionless Peierls phase is $`A=e a A_{\rm phys}/\hbar`$ with $`e>0`$. For the strip remove the last-to-first hopping in $`y`$. In the particle block the $`j,j+1`$ hopping is $`e^{iA_y}(-I-iu s_x/2)`$, with negative sign and reversed phase in the hole block. The finite direction $`x`$ has an antiperiodic boundary condition (a real minus sign on its seam), giving a symmetric momentum grid without the zero mode. I also wrap $`y`$ periodically as a no-edge control with the same number of orbitals.

Use $`u=0.9`$, $`\Delta=0.25`$, $`\mu=0.10`$ and $`B=0.55`$ unless noted. One assignment is $`t_0=20`$ meV and $`a=5`$ nm, with a 5 meV induced gap and 11 meV Zeeman energy. A proximal exchange field can produce the spin splitting in the model. Orbital magnetism, electromagnetic back-reaction, heating of the parent and suppression of its gap are excluded. In another gauge the condensate phase must transform with the potentials. This is a specified short-pulse rigid-pair response of the electron layer, not a claim about an isolated self-consistent order parameter or the radiation of the entire heterostructure.

For $`\xi=4-2\cos k_x-2\cos k_y-\mu`$ and $`g^2=u^2(\sin^2 k_x+\sin^2 k_y)`$, the smaller squared energy at zero field of the **drive** is

```math
E_-^2=\xi^2+g^2+B^2+\Delta^2-2\sqrt{B^2(\xi^2+\Delta^2)+\xi^2g^2}.
```

The product with the larger squared energy is $`(\xi^2+\Delta^2-B^2-g^2)^2+4\Delta^2 g^2`$. Thus along the path from zero to the stated Zeeman field there is one gap closing, at $`k=0`$ and $`|B|=\sqrt{\mu^2+\Delta^2}`$. Its two zero levels form a Dirac cone. In their basis the mass changes linearly with $`|B|`$, and the spin-flip Rashba matrix element has magnitude $`u\Delta |k|/\sqrt{\mu^2+\Delta^2}`$ to first order, since the two particle-hole eigenstates are coupled by the off-diagonal element of $`\tau_z`$. The gap inversion changes the Chern number by one from the time-reversal-invariant zero-field value of zero. A discretized occupied-band [determinant-link calculation](https://arxiv.org/abs/cond-mat/0503172) gives $`-1,+1,0`$ for $`B=0.55,-0.55,0.10`$ respectively in the oriented product convention of the script.

The bulk gap is about 0.205. A mesh on $`[0,\pi]^2`$ with step $`\pi/2048`$ and the eigenvalue Lipschitz bound $`2+u`$ per coordinate give a lower bound above 0.195. For a 32-row strip the two central eigenvalues at continuous diagnostic momentum $`k_x=0`$ are $`\pm0.00164`$, reflecting the small overlap of opposite edges. At $`k_x=0.05,0.10`$ the negative level has energies $`-0.02044,-0.04033`$ with mean row about 2.25, numbering from 0. The positive level is at the far edge. Thus the low-energy branch at the lower edge moves toward **negative** $`x`$ for positive $`B`$. For negative $`B`$ the localizations exchange and this direction reverses. These dispersion tests use continuous momentum to resolve the branch, while the actual dynamics sums over the finite momentum mesh.

## 2. The drive and emitted spectrum

Write $`x=\omega t`$, $`\omega=5`$, and $`C=6`$ cycles. For $`0\le x\le2\pi C`$ use

```math
w=\sin^2(x/2C),\qquad A=A_0 w(a_x\cos x,a_y\sin x),\qquad A_0=0.8 .
```

The photon energy is 100 meV, wavelength about 12.4 microns. The peak field scale $`\hbar\omega_{\rm phys} A_0/(ea)`$ is 16 MV/m. The momentum excursion is substantial on the populated part of the band. The linear reference uses $`(a_x,a_y)=(1,0)`$, and $`+`$ denotes counterclockwise rotation of the two components.

* Equal incident fluence in a common impedance uses $`(1,\pm1)/\sqrt2`$. Indeed the two carrier quadratures have exactly equal integrated squared derivatives for this integer-cycle window by Fourier orthogonality.
* Equal peak vector potential uses $`(1,\pm1)`$. This doubles the integrated intensity.
* Equal peak electric field uses $`(p,\pm p)`$ where $`p=\max_x |(w\cos x)'|`$. For the circle the maximum of $`\sqrt{w^2+(w')^2}`$ is one. For the linear wave the extrema nearest the envelope center are largest by periodicity of the carrier and the decreasing envelope of the derivative amplitude away from center. More explicitly, outside the central two half-cycles the derivative amplitude is bounded by its envelope at distance $`\pi`$ from center, smaller than the value already reached at distance $`\pi/2`$. The script maximizes on the first half-cycle to the right. Time reflection gives the other one.

At zero temperature evolve all negative-energy columns from $`A=0`$ with $`i\dot U=H(t)U`$. For the occupied projector $`\rho(t)`$ take the current per site

```math
J_\alpha(t)=-\frac1{2 L W}\sum_{k_x}\mathrm{Tr}\left[\rho_{k_x}(t)
                   \frac{\partial H_{k_x}}{\partial A_\alpha}\right].
```

$`L,W`$ count longitudinal sites and rows. The factor one half removes Nambu doubling. The derivative of the normal-ordering constant sums to zero (the $`x`$ Peierls trace sums over the entire mesh, and transverse hoppings have zero trace). Both kinetic and spin-orbit current vertices include the instantaneous field.

For radiation along the normal in the coherent, uniform-drive limit, take both transverse components. The intensity is proportional to squared frequency times squared Fourier current. For $`z=J_x+iJ_y`$ let $`z_k`$ be its discrete Fourier transform over the pulse with window $`w^2`$, normalized by the sum of the window. The dimensionless harmonic yield used here is

```math
Y_h=\sum_{|k-hC|< C/2}\left(\frac{k}{C}\right)^2
              \frac{|z_k|^2+|z_{-k}|^2}{2}.
```

Taking both signs avoids confusing the emitted helicity with the incident one. Common radiation and area factors cancel in the ratios. The smooth window suppresses truncation of residual currents. This observable is the in-pulse yield, without assumptions about a late-time relaxation tail.

## 3. Circular versus linear yield

Here are the circular-to-$`x`$-linear ratios on the $`64\times32`$ strip, with $`p=0.983871`$ for the peak-electric-field match.

| comparison | third + | third − | fifth + | fifth − |
|---|---:|---:|---:|---:|
| equal fluence | 0.3981 | 0.1559 | 0.07439 | 0.03065 |
| equal peak electric field | 2.200 | 0.843 | 1.534 | 0.659 |
| equal peak vector potential | 2.391 | 0.914 | 1.779 | 0.766 |

The $`y`$-linear yields are 0.9844 and 0.9884 times the $`x`$-linear ones. Thus helicity-averaged emission is modestly enhanced at fixed peak electric field and strongly reduced at fixed fluence. The distinction matters for a nonlinear observable. Even the sign of an enhancement claim needs a defined intensity convention.

For equal fluence the three yields $`(x,+,-)`$ are $`(3.0384,1.2097,0.47375)\times10^{-5}`$ for the third and $`(4.1260,0.30691,0.12647)\times10^{-9}`$ for the fifth. Put $`D=Y_+-Y_-`$ and $`P=D/(Y_++Y_-)`$. Then $`P=0.4372,0.4164`$. Reflection in the middle of the strip in $`y`$ accompanied by a spin rotation by $`\pi`$ about $`y`$ sends $`B\to-B`$, $`A_y\to-A_y`$, $`J_y\to-J_y`$. All other components in the current measurement transform accordingly and the singlet gap is invariant. This proves the helicity interchange on field reversal, also checked numerically on a $`48\times24`$ strip. Hence a **calibrated** dichroism sign tracks the direction of edge motion for these opposite-field preparations. This symmetry by itself predicts neither the magnitude nor which helicity wins at an arbitrary frequency.

## 4. How much is from the edge?

There is no unique positive decomposition of coherent radiation into sources. Currents add before squaring. I use three operational comparisons, always at equal fluence, keeping the interference terms in recomputing each yield.

### A. Change the boundary condition

The edge excess is the difference between an open and wrapped $`y`$ direction at fixed drive, number of sites and material parameters. It includes all effects of the missing bonds, such as changes in ordinary extended states and multiple reflections.

| size | harmonic | $`D`$ open | $`D`$ wrapped | $`(D_{\rm open}-D_{\rm wrap})/D_{\rm wrap}`$ |
|---|---|---:|---:|---:|
|64 × 32|3|$`7.360\cdot10^{-6}`$|$`8.122\cdot10^{-6}`$|−9.38%|
|64 × 32|5|$`1.804\cdot10^{-10}`$|$`2.001\cdot10^{-10}`$|−9.82%|
|48 × 24|3|$`7.119\cdot10^{-6}`$|$`8.110\cdot10^{-6}`$|−12.21%|
|48 × 24|5|$`1.743\cdot10^{-10}`$|$`1.998\cdot10^{-10}`$|−12.76%|

The excess opposes the bulk difference. Its fractional size times width is about −3 in these checks, consistent with a perimeter correction over these widths. The normalized contrasts $`P`$ of the wrapped $`64\times32`$ system are 0.4366 and 0.4153, nearly unchanged. The wrapped equal-fluence circular-to-linear ratios are (0.4014, 0.1574) and (0.07484, 0.03092). Even the **trivial** $`B=0.10`$ strip has $`P=0.0977,0.1004`$. Broken time reversal and the driven spin-orbit band can produce dichroism with no chiral Majorana requirement.

### B. Resolve the radiating current spatially

Split the open-strip current into the outer four rows on *each* side and the core, sharing transverse-bond current equally between its endpoints. Form $`D_{\rm core}`$ using only the core current with the original full-area normalization. The script's `edge` column is $`1-D_{\rm core}/D_{\rm open}`$. It is about 0.380 for both harmonics at width 32. That is **not** a measure of a new edge mechanism. Even uniform emission has a value $`1-(24/32)^2=0.4375`$ because of coherent addition. Instead compare $`D_{\rm core}/(1-8/W)^2`$ with $`D_{\rm wrap}`$. They agree to 0.15% and 0.60% respectively at width 32 and within 0.7% at width 24. Thus the change relative to an equally sized bulk sheet is well accounted for by the boundary region of the radiating current. The core comparison does not require assuming a decay length or performing an incoherent intensity subtraction.

### C. Change only the occupation of the low-energy edge sector

Let $`S`$ consist of both signs of the undriven levels with $`|E|<0.195`$, below the bulk gap for $`|B|=0.55`$. The finite-system alternate preparation puts each such quasiparticle at half occupation and leaves the rest at zero temperature. The Hamiltonian and pulse are unchanged. If $`\rho_\pm^S`$ are the evolved projectors from the two signs, this changes the generalized density by $`(\rho_+^S-\rho_-^S)/2`$. Particle-hole conjugation at opposite longitudinal momentum maps the positive columns to negative columns under the same drive, and changes the sign of the current vertex. Thus after summing momenta the recalculated current equals the original current **minus** its occupied subgap-column contribution. The `hot` column gives $`1-D_{\rm half}/D_{\rm open}`$.

At width 32 there are 18 occupied columns in the window. I obtain −2.47% and −2.71% for the two harmonics. These signed differences are about a quarter of the boundary excess in A. A tighter $`|E|<0.14`$ selection leaves eight occupied columns and gives only −0.75% and −0.77%. The preparation tests sensitivity to occupation, including all subsequent dynamics of these columns. It does not remove virtual visits to the edge sector by other states. It cannot identify every boundary photon as Majorana radiation. In particular the same absolute energy cutoff in the trivial run can include ordinary bulk states, so I use only the total yields of that control.

## 5. Numerical controls and limits

[check.py](check.py) diagonalizes the initial states and runs [prop.cpp](prop.cpp) on a single CPU thread. Use `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -IB check.py`. A temporary shared library is compiled with g++. The code uses a symmetric step consisting of half pair, longitudinal and even transverse bond gates, a full odd-bond gate, then the reversed half steps. All are exact exponentials of onsite or disjoint-bond Hamiltonians. For example the transverse hopping times its adjoint is $`(1+u^2/4)I`$. The field is sampled at the substep midpoint. Composing symmetric steps of relative durations $`r,1-2r,r`$ with $`r=1/(2-\sqrt[3]2)`$ cancels the cubic error in the extended time evolution and gives fourth order. All columns preserve norm to within $`10^{-10}`$. The script compares a static one-step update with a dense exponential and the current with a centered finite derivative of the Hamiltonian.

The primary run has 40 time steps per cycle. Increasing to 64 gives equal-fluence ratios $`(0.398138,0.155917)`$ and $`(0.074381,0.030650)`$. At $`96\times32`$ with 32 steps they are $`(0.398146,0.155921)`$ and $`(0.074390,0.030653)`$. Changing the analysis window to $`w^3`$ changes normalized dichroism by less than 0.001. In a $`48\times24`$ check with the field reduced by 100, even multiplying the weak-drive third and fifth yields by $`10^4`$ (linear leakage scaling) leaves them far below the strong-drive signals. With ten strong cycles on the smaller strip $`P`$ is 0.4162 and 0.3899, and the occupation-sensitive contributions are −7.03% and −8.18%. Thus the small edge fractions are pulse-specific. See [the full run](output.txt).

The result concerns the specified lattice band and finite pulse, not a universal continuum limit. In particular the fifth harmonic can probe currents sensitive to nonparabolicity. A material prediction needs its high-energy bands and electromagnetic and pairing responses. Prior work on [one-dimensional Majorana strong-field response](https://arxiv.org/abs/2202.03547), [local optical conductivity of chiral edges](https://arxiv.org/abs/2106.05246) and [spin-orbit harmonic selection rules](https://arxiv.org/abs/2005.14293) motivates these distinct tests. For this example a helicity sign can be a useful label of field-reversed states, but the boundary and trivial controls prevent using it alone as a diagnostic of chiral superconductivity.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
