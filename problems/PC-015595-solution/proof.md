# The off-diagonal tidal sum rule is a frequency-converting response

The answer requires **products of transition amplitudes to common intermediate states**. A coherent mass packet can exhibit a tidal beat even though each occupied state is spinless. Its response is generally a two-time kernel. A single static Love number inferred by averaging over the preparation phase can miss the effect entirely.

## Normalization and domain

Use $`\hbar=c=1`$, the asymptotic clock, and the leading electric, negligible-recoil approximation of [Kim and Shim, Eqs. (29), (33), (37)–(39), note 68](https://arxiv.org/pdf/2011.03337). In an orthonormal real basis of spatial symmetric trace-free tensors let $`E_A,Q_A`$ be the five electric tidal and mass quadrupole components. Then

```math
H_{\rm int}=-\tfrac12\sum_A Q_A E_A,\qquad
 \delta\langle Q_A(t)\rangle=4\int_{t_0}^t dt'\,K(t,t')E_A(t').
```

Thus the stationary zero-frequency transform of $`K`$ is $`C_E`$ in their normalization. One tensor component suffices by rotations. This is the intrinsic rest-frame response, with common center-of-mass preparation and elastic point-mass motion removed.

Prepare a density matrix $`\rho`$ at $`t_0`$ on spin-zero levels $`a`$ of energies $`m_a`$, so $`\rho_{ba}=c_b c_a^*`$ for a pure preparation. Over the observation time ignore evaporation and any loss of coherence. The intermediate levels reached by the electric quadrupole are spin-two multiplets $`r`$ of energies $`M_r`$. Include all other quantum numbers in $`r`$. In a real spin-two basis, covariance and Hermiticity give

```math
\langle r,B|Q_A|a\rangle=2g_{ra}\delta_{AB},\qquad
 \Delta_{ra}=M_r-m_a .
```

The reverse vertex is the complex conjugate. In particular the unperturbed spin-zero packet has zero quadrupole.

## Finite-duration kernel

Let $`\tau=t-t'`$, $`T=(t+t')/2`$, $`\Omega_{ab}=m_a-m_b`$, and $`D_{rab}=M_r-(m_a+m_b)/2`$. The spectral result is

```math
\boxed{\ K(t,t')=\Theta(\tau)\sum_{a,b,r}\rho_{ba}\,
 e^{i\Omega_{ab}(T-t_0)}g_{ra}^*g_{rb}\,\sin(D_{rab}\tau).\ } \tag{1}
```

Indeed, first-order time evolution gives $`(i/2)\langle[Q_A(t),Q_B(t')]\rangle`$ for the causal response of $`Q_A`$ to $`E_B`$. Inserting a spin-two resolution of identity, the two ordered products have the same factor

```math
4\delta_{AB}\rho_{ba}g_{ra}^*g_{rb}e^{i\Omega_{ab}(T-t_0)}
```

and opposite time factors $`e^{-iD_{rab}\tau}`$ and $`e^{+iD_{rab}\tau}`$. Subtracting and dividing the response by four gives (1). The paired terms $`ab,ba`$ are real in sum and invariant under rephasing of mass and intermediate eigenvectors. Integrate over a spectral measure if the levels form a continuum. The retarded kernel with its actual window is primary, including for very small gaps.

There are two useful frequency descriptions. The relative-time transform at fixed $`T`$, with the preparation window removed, replaces the sine by

```math
\int_0^\infty e^{i(\omega+i0)\tau}\sin(D\tau)d\tau
 =\frac{D}{D^2-(\omega+i0)^2}.
```

With preparation at $`t_0`$ truncate at $`2(T-t_0)`$ and also enforce any observation cutoff. A static **input** at fixed observation time is a different operation. For $`E_A=E_A^0 e^{-i\omega(t-t_0)}`$ switched on at $`t_0`$, write

```math
\frac{\delta\langle Q_A(t)\rangle}{4E_A^0}
 =\sum_{a,b}\rho_{ba}e^{-i(\omega-\Omega_{ab})(t-t_0)}
 \mathcal C_{ab}(\omega;t-t_0).
```

With $`J_u(x)=\int_0^u e^{ixs}ds`$, including $`J_u(0)=u`$, the exact leading-multipole result is

```math
\mathcal C_{ab}(\omega;u)=\frac i2\sum_r g_{ra}^*g_{rb}
 \left[J_u(\omega-\Delta_{rb})-J_u(\omega+\Delta_{ra})\right].
```

The two different gaps come from replacing $`T`$ by $`t-\tau/2`$ in (1). In the adiabatic steady-probe convention this gives

```math
\boxed{\ \mathcal C_{ab}(\omega)=\frac12\sum_r g_{ra}^*g_{rb}
 \left[\frac1{\Delta_{rb}-\omega-i0}+
       \frac1{\Delta_{ra}+\omega+i0}\right].\ } \tag{2}
```

A finite rectangular switch need not have a pointwise long-time limit. Near a resonance keep $`J_u`$ or include the physically appropriate widths. For gaps bounded away from the probe band the static-input matrix uses half the sum of the two inverse gaps, generally different from the inverse mean gap. The conversion frequency $`\omega-\Omega_{ab}`$ should itself be inside the band of a detector used to infer the response. A complex probe here is shorthand for linear combinations of real probes.

## Rate matching and missing data

For either direction of a nonzero-gap transition denote by $`\Gamma_{ra}`$ the physical downhill single-graviton rate with the spin sums of the cited matching (no extra average over the five upper spin-two polarizations). At their order

```math
\Gamma_{ra}=8G|\Delta_{ra}|^5 |g_{ra}|^2 .
```

One way to see the normalization without a polarization convention ambiguity is to take one isolated intermediate multiplet in (2). The diagonal static coefficient is $`|g_{ra}|^2/\Delta_{ra}`$, to be matched to the pole term of their Eq. (37). This identifies $`|g_{ra}|=|4\widetilde C/m_a|`$ at leading order, and their Eq. (29) gives the displayed rate. A rate averaged over initial spin-two substates must first be multiplied by five. Higher recoil, magnetic and frequency-dependent vertex corrections are outside this matching.

For resolved channels put $`\gamma_{ra}=\arg g_{ra}`$ with all vertices oriented from $`a`$ to $`r`$, conjugating an emission vertex when necessary. The static-input extension of the rate sum, for nonresonant discrete levels, is

```math
\boxed{\ \mathcal C_{ab}(0)=
 \frac1{16G}\sum_r
 \frac{\sqrt{\Gamma_{ra}\Gamma_{rb}}\,e^{i(\gamma_{rb}-\gamma_{ra})}}
 {|\Delta_{ra}\Delta_{rb}|^{5/2}}
 \left(\frac1{\Delta_{ra}}+\frac1{\Delta_{rb}}\right).\ } \tag{3}
```

When the two initial masses are on opposite sides of an intermediate energy, the signed denominators can cancel. For a degenerate shell replace the numerator after removing kinematic factors by the inner product of the two vectors of reduced amplitudes. Its magnitude is bounded by the product of their norms by Cauchy–Schwarz, with equality for parallel vectors. Inclusive rates give only those norms. For a single mass $`a`$ the result reduces to

```math
C_E=\frac1{8G}\left[
 \sum_{M_r>m_a}\frac{\Gamma_{r\to a h}}{(M_r-m_a)^6}
 -
 \sum_{M_r<m_a}\frac{\Gamma_{a\to r h}}{(m_a-M_r)^6}
 \right].
```

The sign is set by the order of energies. It is not an emission phase.

## Coherence test and limitations

For two occupied levels and a constant adiabatic input, the difference from a mixture in $`\delta Q_A/(4E_A)`$ is

```math
2\operatorname{Re}\!\left[c_1^* c_2 e^{i(m_1-m_2)(t-t_0)}
 \mathcal C_{12}(0)\right].
```

A common spin-two level above both masses with nonzero vertices already permits the beat. Shifting one preparation phase by $`\pi`$ flips this signal while leaving the mixture unchanged. Conversely two orthogonal amplitude vectors at each intermediate energy give no interference in (1) at any time. With two degenerate spin-two copies, parallel and orthogonal coupling vectors of the same lengths explicitly realize both possibilities at identical inclusive rates. For a rectangular time average of the adiabatic beat over length $`U`$ the envelope is multiplied by $`\operatorname{sinc}(\Omega_{12}U/2)`$ with $`\operatorname{sinc} x=\sin x/x`$. An incoherent clock, distinguishable recoil or radiation records, or a superselection restriction on the accessible state can eliminate the off-diagonal signal. The answer presumes the coherent preparation and phase reference posited in the question.

These statements determine the transition contribution under the same spectral-saturation assumption as the one-mass sum rule. If a worldline effective theory also contains independent local coefficients $`L_{ab}E_A E_A`$ in the action, they add $`\sum_{ab}\rho_{ba}e^{i\Omega_{ab}(t-t_0)}L_{ab}`$ to the instantaneous susceptibility. Such subtraction terms, or necessary ultraviolet matching data for a divergent sum, are not determined by single-graviton rates. No numerical claim about the microscopic Schwarzschild spectrum or its phase coherence is needed.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
