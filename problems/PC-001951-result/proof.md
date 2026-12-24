# Two-mode guide length halving with passive dispersive tensors and uniform port bounds

Constructive branch for a straight integrated rectangular guide section with both abrupt interfaces included and a declared 0.2 percent full bandwidth.

A half-length anisotropic insert reproduces two unequal modal delays up to 0.05 radians of relative phase error throughout the band, with power transmission above 0.99999 and zero mode conversion in the ideal structure.

## Reference and insert

Take a vacuum rectangular guide embedded in a conducting block with side lengths $`\pi/(0.6 k_0)`$ and $`\pi/(0.75 k_0)`$, where $`k_0=\omega_0/c`$. Select TE10 and TE01, whose cutoff ratios $`a`$ are 0.6 and 0.75. A reference length $`20/k_0`$ gives phases $`20\sqrt{x^2-a^2}`$ at $`x=\omega/\omega_0`$. Their separation is about 2.77 radians at the center. Other modes need not be cut off.

Replace by a uniform insert of length $`10/k_0`$ between unaltered reference ports. Use identical relative permittivity and permeability tensors $`\operatorname{diag}(s,s,h)`$, with

```math
s=1+99/(100-x^2),\qquad h=1-0.5/x^2.
```

These are lossless limits of positive-weight Lorentz and free-carrier oscillators, respectively. In particular the functions frequency times response are Herglotz for the retarded convention, by partial fractions. The design does not use a reciprocal dispersion $`h=1/s`$ over a band. The equality holds at the center. Specify $`0.999\le x\le1.001`$.

## Full transition calculation

The transverse vector of either TE mode is the same rotated gradient of a Neumann eigenfunction on both sides. Substitution in the curl equations gives internal propagation constant in units $`k_0`$ and admittance ratio

```math
b=\sqrt{s^2x^2-(s/h)a^2},\qquad q=b/(s\sqrt{x^2-a^2}).
```

Tangential electric and magnetic continuity thus close separately on each mode, including reflection, with no transverse distortion. The two interfaces require zero extra propagation length. Using the question's negative phase convention, $`r=(1-q)/(1+q)`$ and

```math
t=\frac{(1-r^2)e^{-10ib}}{1-r^2e^{-20ib}}.
```

This is power-normalized between identical exterior ports. At $`x=1`$, $`q=1`$ and $`b=2\sqrt{1-a^2}`$ exactly.

## Uniform budget

Direct endpoint bounds give $`|s-2|<0.000021`$, $`|h-1/2|<0.001003`$, hence $`|s/h-4|<0.0082`$. Thus

```math
|b^2-4(x^2-a^2)|\le 0.000085+0.0082a^2.
```

For $`a=0.6`$ the denominator $`b+2\sqrt{x^2-a^2}`$ exceeds 3.18, for $`a=0.75`$ it exceeds 2.63. The two single-pass phase errors are therefore below 0.010 and 0.018 radian respectively. Also $`|q-1|<0.0015`$, so $`|r|<0.00076`$. Each internal-reflection phase correction is at most $`\arcsin(r^2)`$ and power transmission is at least $`[(1-r^2)/(1+r^2)]^2`$. Adding the two phase budgets proves the relative tolerance with margin. The result persists for sufficiently small positive oscillator losses by uniform continuity on this compact interval, though the quoted numbers use zero loss. Breaking cross-section uniformity would require a separate mode-conversion analysis.

## Context and sources

The photonics roadmap motivates propagation compression. I apply the transformation-optics stretch idea with separate passive axial and transverse dispersions, checking the finite-slab scattering errors in the reference basis. I found no earlier Commons solution.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1951) · [arXiv 2503.00519](https://arxiv.org/abs/2503.00519)
