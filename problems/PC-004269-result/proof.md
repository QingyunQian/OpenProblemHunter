# Spin-pumping exponents from exchange-visible interband Bogoliubov shells

Zero-temperature bulk mean-field response at a weak local contact. General spectral prescription and threshold, regular-shell asymptotics and explicit exchange-split examples.

The exponents are determined by pairs of visible energy shells and the antisymmetrized spin vertex. In a two-band model with the same axial gap symmetry one obtains fifth, third or first power for transverse absorption by changing how many spin blocks develop residual sheets. Exact band selectivity can remove an entire gapless contribution.

## Exact prescription

Let $`h(k)`$ include exchange splitting and orbital hybridization. Diagonalize

```math
\mathcal H(k)=\begin{pmatrix}h(k)&\Delta(k)\\\Delta^\dagger(k)&-h^T(-k)\end{pmatrix},\quad \Delta(k)=-\Delta^T(-k).
```

Use positive modes $`i=(k,\nu)`$ with energies $`E_i`$ and normalized amplitudes at the contact, $`c=\sum_i (u_i\gamma_i+v_i^*\gamma_i^\dagger)`$, with volume factors in the momentum measure. For spin component $`a`$ let $`J_a`$ be the electron exchange vertex, e.g. $`G\otimes\sigma_a/2`$ with a Hermitian orbital matrix. Include Bloch overlaps on both legs when changing basis. The pair amplitude is

```math
L_a(i,j)=u_i^\dagger J_a v_j^*-u_j^\dagger J_a v_i^*.
```

For nonlocal form factors use the matrix for each ordering separately. At positive energy $`w=\hbar\Omega`$ the absorptive matrix in the positive spectral sign convention is

```math
K_{ab}(w)=\frac{\pi}{2}\sum_{i,j}L_a(i,j)^* L_b(i,j)\delta(w-E_i-E_j).
```

This follows by acting on the quasiparticle vacuum. The second term comes from anticommutation and the half removes double counting. A polarization $`e`$ sees $`e^\dagger K e`$. This retains interference even at a local vertex. In a spin-conserving equal-spin problem $`z`$ creates two excitations in the same spin block, while $`x,y`$ create one in each.

The threshold is the infimum of $`E_i+E_j`$ in the support of the pair measure weighted by $`|\sum e_aL_a|^2`$. In particular a transverse response can be gapped even when one spin block has a Fermi surface. For a quantitative test integrate on energy shells with measures $`dS/((2\pi)^D|\nabla E|)`$, including all components. Write the resulting double shell integral of the squared vertex as $`F(E,E')`$. Then

```math
K_e(w)=\frac{\pi w}{2}\int_0^1 F(wx,w(1-x))\,dx.
```

If $`F(wx,w(1-x))/w^{p+q+2l}`$ has an integrably dominated limit $`f(x)`$ of positive integral, the leading coefficient is $`\pi\int f/2`$ and exponent $`1+p+q+2l`$. Here $`p,q`$ are the shell DOS powers and $`l`$ is the first visible vertex order. For a constant shell average with densities $`aE^p,bE^q`$ this uses the beta factor $`\mathrm B(p+1,q+1)`$. A regular zero manifold of codimension $`c`$ with linear transverse dispersion has $`p=c-1`$ by radial integration. Anisotropic transverse powers $`s_i`$ give $`p=\sum_i1/s_i-1`$ by rescaling when the scaled shell is regular. Positive contributions add, so take the smallest active exponent. Singular van Hove cases can carry logarithms, for which the exact integral remains applicable.

## Two exchange-split bands

Per spin take dispersions $`\xi_\sigma(k)\pm\delta_\sigma`$ with even $`\xi_\sigma`$ and $`\delta_\sigma\ge0`$, and pure gap $`f_\sigma(k)\tau_x`$ in band space with odd $`f_\sigma`$. The two electron-hole subblocks give positive energies

```math
R+\delta_\sigma,\quad |R-\delta_\sigma|,\qquad R=\sqrt{\xi_\sigma^2+|f_\sigma|^2}.
```

Thus mismatch missing the range of $`R`$ gives a gap, matched dispersions retain its nodes, and a regular level $`R=\delta_\sigma>0`$ gives a residual surface. At small nonzero mismatch around a linear point node the surface DOS scales as $`\delta_\sigma^2`$ by shell area. The asymptotically linear response can therefore have a small coefficient. Matched scaling is recovered at energies large compared with mismatch and small compared with gap variation scales.

For clarity choose spherical spin sheets of different radii, $`f_\sigma=v_\sigma(k_x-i k_y)`$, small mismatches and identity orbital exchange. On a residual surface the positive low mode just outside is in $`(e_2,h_1)`$ and just inside is in $`(e_1,h_2)`$. Both sides carry nonzero particle and hole weights on open angular patches. Choosing opposite blocks gives nonzero direct terms. The anomalous interference averages to zero by independent azimuths since the gap winds. The same argument works at a matched point node with both blocks available. Hence paired spin exponents $`p_\sigma`$ are two at match and zero at mismatch. The transverse exponent is $`1+p_\uparrow+p_\downarrow`$, the longitudinal $`1+2\min p_\sigma`$. The ordered pairs of response exponents are $`(5,5),(3,1),(1,1)`$ for zero, one or two mismatches. A linear line node gives one instead of two at match. By contrast intraband axial pairing on each shifted sphere still has point nodes and yields $`(5,5)`$ until a sheet disappears or another gapless sector enters.

For an exact selection example let the up block have a residual surface only in orbitals 1 and 2 and the down block only in 3 and 4. Make the complementary blocks gapped with no hybridization, e.g. by moving their bands off the Fermi level. Identity orbital exchange kills the low transverse contribution identically although both spin densities of states are positive. The longitudinal channel remains linear. Mixing the two orbital pairs in the exchange restores linear transverse absorption for generic overlaps.

## From spectra to currents

With transverse isotropy and no circular asymmetry, in the normalization of Eqs. (9) and (10) of 2301.11027 the currents are $`I_z=\mathcal D K_{xx}`$ and $`I_x=\mathcal D(K_{yy}+K_{zz})/2`$, with $`\mathcal D`$ proportional to the microwave-induced magnon occupation change times the absorptive uniform insulator propagator divided by insulator spin. Count the squared exchange only once, here in $`K`$. For general circular drive about a unit axis take $`e=(e_1\pm i e_2)/\sqrt2`$ in its transverse plane and use $`\mathcal D e^\dagger K e`$ with the driven sense. This follows by the pair creation rate for that rotating vertex. An extra drive power $`\mathcal D\sim\Omega^a`$ adds $`a`$ to the measured exponent. Fitting a raw resonance trace to a pure quasiparticle power without that calibration is unwarranted.

## Context and sources

The conversion to currents uses the spin-pumping convention of 2301.11027. For context on Bogoliubov Fermi surfaces see 2004.00621. Here I give the interband vertex criterion including a band-selection obstruction and an explicit mismatch crossover. I found no earlier answer on this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4269) · [arXiv 2301.11027](https://arxiv.org/abs/2301.11027) · [arXiv 2004.00621](https://arxiv.org/abs/2004.00621)
