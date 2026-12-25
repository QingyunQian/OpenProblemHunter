# Ordered-photon overlap and flux bounds give opposite high-loading limits for a Raman cascade

Two rigorous simultaneous limits for overlapping Gaussian Fock pulses and a correlated family at fixed loading. The central regime of fixed bandwidth times lifetime remains open.

Write $`W=\delta\gamma_g`$ with intensity standard deviation $`\delta`$. At nonzero fixed loading, relative mean undercount tends to zero for $`W\gg N^3`$, and tends to one for $`W\ll1/N`$. The uniform splitter tends to a strictly intermediate value. I also give a finite-input test using one-coordinate translation moduli of the ordered wavefunction.

## Universal comparator

Let $`N/(n+1)\to\rho\in(0,1]`$. A uniform passive device with one incident spatial input and flat splitting has mean clicks $`(n+1)[1-(1-1/(n+1))^N]`$, even with temporal correlations. Indeed the event of avoiding one port multiplies each creation wavefunction by a spatial isometry times $`\sqrt{1-1/(n+1)}`$. The relative mean undercount tends to $`1-(1-e^{-\rho})/\rho`$.

## A short-pulse obstruction with no time truncation

Work in retarded time, absorbing static propagation phases. With incident flux $`I(t)`$, the last output annihilation field is the incident field plus the sum $`L(t)`$ of evolved forward dipoles. Hence $`\|L(t)\|\le n\sqrt{\gamma_g}`$. By Cauchy-Schwarz the drop in expected forward flux at each time is bounded above by $`2n\sqrt{\gamma_g I(t)}`$ (drop the nonpositive squared-dipole term). This input-output statement can equivalently be applied to the adapted infinitesimal flux increments. Integrating and using number conservation, each removed photon contributes at most one Raman click and the remaining port contributes at most one. Thus

```math
\frac{\mathbb E K}{N}\le \frac1N+\frac{2n\sqrt{\gamma_g}}{N}\int\sqrt{I(t)}dt.
```

For Gaussian intensity of variance $`\delta^2`$ and total mass $`N`$ the integral is $`(8\pi)^{1/4}\sqrt{N\delta}`$. The conclusion follows for $`NW\to0`$. This allows arbitrary storage and subsequent fluorescence. For any correlated state supported on an interval of length $`L`$ replace the integral by $`\sqrt{NL}`$.

## A many-photon overlap identity

Use the normalized ordered wavefunction $`f`$ on $`t_1<\cdots<t_N`$ (the symmetric amplitude multiplied by $`\sqrt{N!}`$ there and zero elsewhere). Each atom passes the remaining forward field to the next one. In a chiral cascade the total isometry factors by stages: discretize time into field bins and commute interactions on different bins and different atoms to group them by atom. This reordering preserves the order on each atom and each bin. Earlier Raman fields are spectators.

Compare stage $`j`$ after $`j-1`$ **ideal** stages to an isometry sending the earliest remaining photon to its Raman channel with amplitude $`-1`$, leaving later photons unchanged. Previous Raman timestamps label spectator coordinates. In the overlap with the ideal output project onto one Raman photon at $`s`$ and every remaining forward photon strictly later than $`s`$. Any earlier forward emission or transmission is orthogonal. Before $`s`$ the only possible successful history is absorption of the first remaining input at $`t<s`$, excited-state survival with no output, and Raman emission at $`s`$. Indeed there is capacity for only one excitation and forward photons cannot return. Its kernel is $`-\gamma_g\exp[-\gamma_g(s-t)]`$ since the two decay rates are each $`\gamma_g`$. After the Raman emission the atom is dark. These rules also follow by expanding the bin evolution in this projected sector: absorption and emission each supply one square-root rate, while the excited vacuum amplitude decays at the half-sum rate.

Therefore the squared error on this input, using unitarity including all other outputs, is exactly

```math
e_j^2=2\int_0^\infty \gamma_g e^{-\gamma_g u}
 [1-\operatorname{Re}\langle f,T_j(u)f\rangle]du,
```

where $`T_j`$ shifts just coordinate $`j`$ forward by $`u`$ in the zero extension. The overlap integral imposes both orderings automatically. Distinct earlier Raman times retain their order in the ideal bra. This calculation does not discard unsuccessful amplitudes in later stages.

Telescope the physical and ideal products through $`M=\min(n,N)`$ stages. Norm preservation on the remaining physical suffix gives total distance at most $`\sum e_j`$. Projecting onto outcomes with fewer than $`M`$ Raman clicks annihilates the ideal output. The relative mean undercount is therefore at most

```math
(N-M)/N+M\sum_{j=1}^M e_j^2.
```

This remains valid if $`N`$ exceeds $`n`$ by a sublinear amount.

## Gaussian bound and correlated example

For the transform-limited Gaussian, completing the square at the midpoint of coordinate $`j`$ gives the overlap as $`e^{-u^2/(8\delta^2)}`$ times the probability that both adjacent spacings of Gaussian order statistics exceed $`u/2`$, ignoring missing neighbors. Summing failure probabilities over $`j`$ counts each close adjacent pair at most twice. Bound their number by all unordered pairs and use $`\Pr(|X-Y|\le u/2)\le u/(2\sqrt\pi\delta)`$ for independent draws. In units $`v=\gamma_g u`$, the summed overlap loss is at most $`Mv^2/(8W^2)+N(N-1)v/(2\sqrt{\pi}W)`$. Integrate **both** terms against $`2 e^{-v}dv`$, whose first and second moments are 2 and 4 respectively. This gives

```math
\sum_{j\le M}e_j^2\le\frac{M}{2 W^2}+\frac{N(N-1)}{\sqrt\pi W}.
```

This proves the broad-pulse result. For $`W=cN^3`$ a sufficient advantage already holds if $`1/(\sqrt\pi c)`$ is smaller than the splitter limit.

For an explicitly correlated pure input, take equal coherent superposition of two trains in disjoint early and late frames. Each train places one photon in each of $`N`$ disjoint slots of width $`w`$ with normalized sine envelope $`\sqrt{2/w}\sin(\pi t/w)`$ in slot coordinates. All slots shift together. For $`N\ge2`$ each ordered partial derivative has norm $`\pi/w`$ by disjoint support. Translation in the full zero extension then gives $`e_j^2\le2\pi^2/(\gamma_g w)^2`$. Thus $`\gamma_g w\gg N`$ suffices for vanishing undercount. Conversely compress both frames into total duration $`o(1/(N\gamma_g))`$ and the opposite limit follows from flux. A single rms width without the correlation structure cannot be substituted for the translation test.

## Context and sources

The SPRINT model and comparison are from arXiv:2507.09034, including its one-photon amplitude. I use the causal no-earlier-output sector of the many-photon isometry and bound coherent errors without assuming independent subtractions. No earlier Commons solution found.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6524) · [arXiv 2507.09034](https://arxiv.org/abs/2507.09034)
