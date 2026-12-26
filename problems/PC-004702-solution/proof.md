# Damping of three spatial modes with a dynamical molecular bath

For the benchmark below I get these **amplitude** decay rates. The convention for a measured spatial moment is $`e^{-\Gamma t}\cos(2\pi f t+\varphi)`$. Rates in the third column are inverse times, without a factor $`2\pi`$.

| mode | oscillation frequency (GHz) | $`\Gamma`$ per ns | $`1/\Gamma`$ (ps) |
|---|---:|---:|---:|
| dipole | 35.40 | 7.81 | 128 |
| breathing | 71.61 | 15.75 | 63.5 |
| quadrupole | 71.20 | 15.66 | 63.9 |

These are poles of a specified driven photon–dye–heat system. They predict about 4.5 oscillations per e-fold. There is no parameter-free value of the damping. For example, changing the dye absorption and emission coefficients together while preserving their thermal ratio gives a dipole rate as low as 0.181 per ns in a second worked case. I give a rate prescription, a reproducible pump configuration, numerical convergence checks and controls separating the contributions. The numbers should not be assigned to an unspecified dye or identified with a fit of the original pulsed apparatus.

## 1. Microscopic channels and mean-field order

Use a single polarization, a fixed longitudinal family, and transverse harmonic confinement. Let time be in units $`\Omega^{-1}`$, length in oscillator lengths $`l=(\hbar/m\Omega)^{1/2}`$ and one-particle energy in $`\hbar\Omega`$. All rates in equations below have been divided by $`\Omega`$. The spatial coordinate $`r`$ is dimensionless. Use a real orthonormal transverse basis $`u_j(r)`$ of the *stationary heated* cavity. Frequency-dependent bath coefficients refer to the lines at this operating point. The field still evolves with the changing potential.

Here is an effective microscopic choice after fast rovibrational dephasing. It follows the incoherent molecular absorption/emission approach of [Kirton and Keeling](https://arxiv.org/abs/1303.3459) with local, spectrally weighted jumps. Let $`M`$ be the number of molecules per unit dimensionless area. For a two-state molecule at $`r`$, define

```math
a_C(r)=\sum_j\sqrt{C_j}\,u_j(r)a_j,\qquad C=A,B
```

using photon annihilators $`a_j`$. The $`A_j,B_j`$ are absorption and emission rates for fully available molecules integrated over the uniform dye. Use Lindblad dissipators with the following jump operators:

```math
\sqrt{(1-\epsilon)/M}\,\sigma^+a_A(r),\qquad
 M^{-1/2}\sigma^-a_B^\dagger(r),\qquad
 \sqrt{\epsilon/M}\,P_g a_A(r),\qquad
 \sqrt{P(r)}\,\sigma^+,\qquad \sqrt\gamma\,\sigma^- .
```

Add mirror jumps $`\sqrt\kappa a_j`$. The third molecular channel is absorption followed by rapid internal conversion back to the ground state, $`P_g=|g\rangle\langle g|`$. This fraction $`\epsilon`$ of absorptions deposits heat. The other decay $`\gamma`$ models radiation into unconfined modes. This separates the probability of prompt nonradiative loss from the lifetime of stored dye excitations. It is one explicit realization of non-unit radiative yield. A solvent heated primarily by delayed nonradiative decay would instead require its own heat source proportional to the excited population. Heating from pump and background processes is subtracted or taken spatially uniform.

I use a Markov model with indistinguishable nearby transverse lines in the local jump amplitudes, diagonal rates obeying Kennard–Stepanov for the bright channel. This selects geometric means for the intermode coefficients. It is a positive dissipator by construction. Fully frequency-resolved jumps are tested below as a control. The bath is broad on the small scale of the collective shifts. Dispersive line shifts are included in the reference cavity parameters. The calculation neglects variations of the rates themselves with the small oscillatory solvent temperature.

Factorize the molecular occupations and the coherent field, writing $`\alpha_j=\langle a_j\rangle`$, $`\psi=\sum_j u_j\alpha_j`$, $`\psi_C=\sum_j\sqrt{C_j}u_j\alpha_j`$. Write $`F(r)`$ for the excited fraction. To leading order at large occupation the resulting equations are

```math
\dot\alpha_j=-i\langle u_j,(h+U)\psi\rangle-\kappa\alpha_j/2
 +\frac12\int u_j
 \left[\sqrt{B_j}F\psi_B-\sqrt{A_j}(1-F)\psi_A\right]d^2r ,
 \quad h=\frac{-\nabla^2+r^2}{2},
```


```math
\dot F=P(1-F)-\gamma F+
 \frac{(1-\epsilon)(1-F)|\psi_A|^2-F|\psi_B|^2}{M}.
 \tag{1}
```

For example, using the adjoint dissipator on $`a_j`$ gives half the stimulated gain or loss matrix element. On $`P_e`$ it gives the full event rate. Summing photon number and $`M\int F`$ cancels bright stimulated exchange and leaves the heat-producing loss, mirror leakage, pump and external fluorescence with their physical signs.

This is the coherent linear response at leading mean-field order. For a fixed finite optical basis the spontaneous term in the population equation would include $`-F\sum_j B_j u_j^2/M`$, and incoherent photon occupations would enter beyond the coherent approximation. At fixed $`N/M`$ the displayed stimulated terms survive while that spontaneous term vanishes in a large-system limit with fixed rates, mode count and heat per macroscopic density. The calculation is for this order, without a claim of small fluctuation corrections at threshold. In particular it computes neither individual-photon survival times nor the linewidth of the global phase.

With $`\Theta`$ the temperature rise, $`U=g\Theta`$ the dimensionless optical shift and $`C_v`$ the volumetric heat capacity, the heat equation is

```math
\dot U=D\nabla^2U-\delta U+\xi\epsilon(1-F)|\psi_A|^2,\quad
 D=\frac{k_{\rm th}}{C_v l^2\Omega},\quad
 \delta=\frac1{\tau\Omega},\quad
 g=-\frac{\omega_c}{\Omega n_0}\frac{dn}{dT},\quad
 \xi=\frac{g\hbar\omega_c}{C_v L_z l^2}.
 \tag{2}
```

Each dark event releases $`\hbar\omega_c`$ neglecting the tiny relative transverse energy. The heat response has poles of its own and is neither spatially local nor instantaneous. I impose a fixed-temperature rim and zero field at radius $`12l`$. The thermo-optic model and the spatial observables follow [Stein, Vewinger and Pelster, especially Eqs. (1)–(2) and the damping discussion](https://arxiv.org/pdf/1906.06214).

## 2. An exactly specified pumped state

Let $`N`$ be the condensate occupation. Denote ground-mode coefficients by $`A,B`$ without indices, and fix

```math
F_0=\frac{A+\kappa}{A+B},\qquad
 \psi_0=\sqrt N\,u_0,\qquad
 (h+U_0)u_j=e_j u_j,\qquad
 (\delta-D\nabla^2)U_0=\xi\epsilon(1-F_0)AN u_0^2 .
```

Use the positive normalized ground solution and set the pump once, with $`W=N/M`$,

```math
P(r)=\frac{\gamma F_0+W[\kappa+\epsilon A(1-F_0)]u_0^2}{1-F_0}.
```

This is a broad pedestal plus a small additional pump matched to the condensate. There is no tracking of the moving field by the pump. Substitution shows that the stationary inversion is uniform, the ground gain is clamped to mirror loss and $`\alpha_0`$ rotates at $`e_0`$. Existence requires $`B>\kappa`$. The heat problem for the stationary state is also the minimization at unit norm of $`\langle u,hu\rangle`$ plus the positive quadratic form in $`|u|^2`$ with kernel $`\xi\epsilon(1-F_0)AN(\delta-D\nabla^2)^{-1}/2`$. In the disk this gives a nodeless solution by the direct method and ground-state positivity. The kinetic energy as a function of density is convex and the kernel strictly positive, selecting one ground density.

### Parameters and what is assumed

* The confinement and solvent scale are based on [Stein et al.](https://arxiv.org/pdf/1906.06214). Use $`\Omega/(2\pi)=37`$ GHz, $`L_z=1.5`$ microns, $`n_0=1.46`$, $`dn/dT=-4.68\cdot10^{-4}`$ per K, thermal conductivity $`0.26`$ W per m K, $`C_v=1110(144.5)/0.06207`$ J per cubic meter K (molar heat capacity converted using ethylene glycol molar mass in kg/mol), and $`\tau=0.1`$ s.
* To anchor exchange rates I use the single-mode scales in [Sazhin et al., experimental protocol and Methods](https://arxiv.org/pdf/2403.04705). Use vacuum cutoff wavelength 570 nm, $`T=300`$ K, $`\kappa\Omega=6.4\cdot10^9`$ per second, $`\gamma\Omega=2\cdot10^8`$ per second, effective molecule number $`\bar M=5.4\cdot10^9`$, effective emission coefficient 25,000 per second, and detuning $`-3.87 k_BT`$. These are from a different experiment. I specify the translation into a spatial model below. The benchmark is a continuous pump with $`N=10^5`$ and assumed prompt quench probability $`\epsilon=10^{-6}`$. This small branch is chosen to keep the continuous heat load in the weak-lens regime. It is not a measured dye quantum defect or the pulsed duty cycle.
* Use $`m=\hbar\omega_c(n_0/c_{\rm vac})^2`$, $`M=\bar M/(2\pi)`$ and $`B\Omega=25000\bar M`$ per second. The area $`2\pi`$ is the inverse integral of the fourth power of the cold oscillator ground mode. Thus the effective single-mode coupling, equal to $`B`$ divided by the participation number of molecules in the cold mode, is as specified. This participation-area prescription is a modeling choice. For $`\Delta_j=e_j-e_0`$, use $`A=B e^{-3.87}/(1-\epsilon)`$ and

```math
A_j=A,\qquad B_j=B\exp(-b_T\Delta_j),\qquad b_T=\hbar\Omega/(k_BT).
```

The detuning is specified at the heated ground line. The absorption spectrum is approximated as flat over the relevant few transverse levels. This is the local expansion whose uncertainty is tested below.

The numerical length is $`7.408`$ microns, $`D\Omega=1833.3`$ per second, $`g=4.557`$ per K, $`\xi=7.465\cdot10^{-9}`$ and $`b_T=0.0059191`$. The excited fraction is 0.02048, peak pump rate $`4.41\cdot10^6`$ per second and central temperature rise about 0.101 K.

## 3. The spatial pole calculation

Work in the rotating frame, and expand the small coherent deviation in units of $`\sqrt N`$ as $`X_j+iY_j`$. In a sector of definite real angular harmonic define the injection map $`Gv=u_0\sum_j u_j v_j`$ with its area adjoint $`G^*`$. Put $`p=F-F_0`$, $`s=U-U_0`$ and define

```math
a_j=\sqrt{AA_j},\qquad b_j=\sqrt{BB_j},\qquad
 d_j=\big[(1-F_0)A_j+\kappa-F_0 B_j\big]/2,
```


```math
R=P+\gamma+W[(1-\epsilon)A+B]u_0^2,\qquad
 I_j=2W[(1-F_0)(1-\epsilon)a_j-F_0 b_j].
```

Here modal arrays act diagonally. The symbol $`a_j`$ in this linear system is a coefficient, distinct from the annihilators above. With $`H_T=\delta-D\nabla^2`$ the full eigenproblem is

```math
\begin{aligned}
 \lambda X&=-dX+\Delta Y+\tfrac12(a+b)G^*p,\\
 \lambda Y&=-\Delta X-dY-G^*s,\\
 \lambda p&=-Rp+G I X,\\
 \lambda s&=-H_T s+\xi\epsilon N
 \left[2(1-F_0)G a X-Au_0^2p\right].
 \end{aligned} \tag{3}
```

In particular the effective responses would involve $`(\lambda+R)^{-1}`$ and $`(\lambda+H_T)^{-1}`$ if eliminated. Setting $`\lambda=0`$ in either is generally incorrect for collective motion.

Identify the dipole from the $`m_{\rm ang}=1`$ sector at its first radial line, breathing from the second radial line of $`m_{\rm ang}=0`$, and quadrupole from the first of $`m_{\rm ang}=2`$. Retain the ground amplitude and remove the cyclic overall phase. The code checks visibility for the density moments $`x`$, $`r^2-\langle r^2\rangle_0`$ and $`x^2-y^2`$, corresponding to center, normalized width and shape. With $`v_j=\int u_0 u_j\,{\cal O}\,d^2r`$ the kick is $`K=(0,-v,0,0)^T`$ and readout row $`C=(v^T,0,0,0)`$ up to fixed scales. For right and left eigenvectors $`y,l`$, the pole weight relative to a single undamped oscillator with this total coupling is

```math
\frac{2|(Cy)(l^\dagger K)/(l^\dagger y)|}{v^T v}.
```

The three weights are within 0.001 of one in the benchmark. They are residues, not positive probabilities. This checks that the reported poles are actually excited and measured. For each conjugate pair I use $`\Gamma=-\Omega\operatorname{Re}\lambda`$ and $`f=\Omega|\operatorname{Im}\lambda|/(2\pi)`$.

### Why the rates are positive, and why they are not the absorption rates

For frozen *perturbations* of both bath variables (retaining their stationary values), the analytic damping in (3) is

```math
\Gamma^{(0)}_j=\Omega d_j=\frac{\Omega F_0 B}{2}(1-e^{-b_T\Delta_j}).
```

Absorption, emission and mirror loss cancel for the condensate. Their **difference at the excited line**, including the thermal variation of stimulated emission, damps the transverse coherent beat. The dye has a second effect through the changing inversion. In this example most of the molecular correction comes from differential gain. Removing the spectral slope by making both spectra flat at the same ground values leaves only about $`0.00019,0.000075,0.000017`$ per ns in the coarse-grid test. A featureless gain term cannot reproduce the result.

At 120 radial cells, restoring population dynamics with the full heat equation increases the three rates by about $`9.54\cdot10^4,3.42\cdot10^5,2.02\cdot10^5`$ per second compared with fixed inversion. Restoring the time-varying temperature at dynamic inversion contributes about $`-165,-83,-42`$ per second. The sign of that small delayed effect is antidamping. The *static* thermal lens is important. It softens the harmonic spacings and decreases the differential gain damping. With heating removed the dipole damping is about 8.16 per ns. Tripling the quench fraction gives about 7.15 per ns. This accounts explicitly for both the real shifts and the imaginary part and does not use a reabsorption time as a phenomenological damping constant.

## 4. Convergence and transfer to other conditions

[check.py](check.py) solves the static heat equation and ground eigenproblem by mixing iterates until the dimensionless potential residual is below $`10^{-11}`$. The radial Laplacian uses conservative centered fluxes with cell-center radii $`(i+1/2)\Delta r`$, regular origin, a half-cell distance to the outer Dirichlet wall and weights $`2\pi r_i\Delta r`$. Angular functions are 1 or $`\sqrt2\cos(m_{\rm ang}\varphi)`$ with angular mean-square one. Population and heat variables are retained at every radius. The linear matrices use 12 photon radial modes per angular sector. The code also differentiates the original local nonlinear equations numerically with an independent angular projection and checks each block of (3) to relative $`10^{-7}`$ before deleting phase.

| radial cells | dipole | breathing | quadrupole |
|---:|---:|---:|---:|
|120|7.80532|15.70604|15.65470|
|240|7.80615|15.73569|15.65597|
|480|7.80636|15.74309|15.65628|
|second-order extrapolation|7.80643|15.74556|15.65639|

These entries are per ns. Extrapolating instead from the two coarser meshes gives 7.80643, 15.74558, 15.65639. Changing 6 to 24 photon modes leaves the displayed coarse rates unchanged. At common radial spacing $`1/15`$, changing the rim from 8 to 16 oscillator lengths changes the damping by at most 0.002 per ns. The baseline reduced matrices have negative spectral abscissa in the three sectors, with slow thermal poles distinct from the bright oscillatory poles. The eigenpair residuals are below $`10^{-10}`$ in oscillator units. These are convergence diagnostics, not rigorous enclosures.

Parameter uncertainties are much larger. On the 120-cell mesh, using $`\bar M=3.9,6.9`$ billion gives dipole rates 5.71 and 9.85 per ns and breathing rates 11.46 and 19.88 per ns. Tilting *both* rate spectra by the same factor $`e^{2b_T\Delta_j}`$ preserves Kennard–Stepanov and gives rates 7.86, 16.00 and 15.94 per ns. The secular control drops intermode interference in the jumps, keeping diagonal rates. The selected damping rates stay within 0.001 per ns of the main coarse-grid predictions. These controls test the broad-band assumption and the coherence of exchange channels separately.

Finally the benchmark has a fast bare absorption time $`1/[(1-F_0)A\Omega]`$ near 0.36 ps. To compare with the 10–100 ps scale discussed by Stein et al., reduce both coefficients to 2% with fixed molecular participation, readjusting the pump by the same prescription. Then the bare time is about 18 ps. At 120 cells I find about **0.181, 0.360 and 0.361 per ns**. Even within one class of closures the predicted damping time can then be several nanoseconds. This dependence, and the separate sensitivity to rate slopes, are reasons to measure the dye spectra and reservoir state on the same cavity. The original question specifies neither those rates nor the pump, spatial overlap, heat yield and thermal boundary needed for an apparatus-specific numerical prediction.

[Full numerical output](output.txt) contains controls in dipole, breathing, quadrupole order. The single-mode reservoir dynamics of [Sazhin et al.](https://arxiv.org/abs/2403.04705) and the multimode population description of [Krauß et al.](https://arxiv.org/abs/2510.05917) motivate the molecular terms. Equation (3) additionally retains intermode coherent quadratures, local inversion oscillations and a spatial heat resolvent. All three are needed to pose the spatial damping problem in this model.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
