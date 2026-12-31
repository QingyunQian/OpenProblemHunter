# PC-5991 · Sharp range of the quartic first passage at fixed normalized peak height

**Partial result.** Part 3 at the level of admissible spectral shapes. The result tests what follows from the definitions. It does not establish the realizability of the examples by structural glasses, constancy across annealing histories or trends across glass formers.

This replaces the previous threshold implication with a necessity and sufficiency proof and an explicit condition for restoring the implication. The earlier 33-state analysis and the regional classification are withdrawn. The missing raw inputs preclude a reliable protocol sensitivity test.

## Definitions and sharp statement

Use the excess spectrum itself, not its quotient by frequency squared. Normalize $x=\omega/\omega_p$ and $D(x)=D_G(\omega_px)/D_G(\omega_p)$. Assume $D$ is positive continuous for $x>0$, strictly increasing up to $D(1)=1$, strictly decreasing thereafter, with $D(x)\sim Gx^4$ at zero, $G=\Gamma>0$. Set $R=Gx^4/D$ and take the **first** $t>0$ with $R(t)=2$, with no trough cut, smoothing or switching rule. Continuity and the bound $D\le1$ ensure existence, since $R(0+)=1$ and $R(x)\to\infty$.

At fixed $G$, the exact range is

- $G>2$ gives $(0,(2/G)^{1/4})$.
- $G=2$ gives $(0,1]$.
- $G<2$ gives $(0,1)\cup(1,(2/G)^{1/4})$.

Indeed $Gt^4=2D(t)\le2$ with equality only at $t=1$, and $R(1)=G$. This bound requires the peak to dominate the spectrum at the crossing. Merely calling it a local low-frequency maximum cannot ensure that dominance at a later crossing.

## Construction for every point in the range

For $t<1$, put $s=\tfrac12(t+\min\{1,(2/(Gt))^{1/3}\})$ and define $R$ on $(0,1]$ in three pieces. Take $1$ up to $t/2$, $2x/t$ from $t/2$ to $s$, then
$$R(x)=(2s/t)(x/s)^b,\qquad b=\log(Gt/(2s))/\log(1/s).$$
Since $Gt^4<2$, one has $t<s<1$ and $G<2/(ts^3)$, hence $b<4$. Thus $D=Gx^4/R$ increases strictly to 1. Continue $D=x^{-2}$ beyond 1. The first crossing at $t$ is transverse even if $R$ later falls below 2.

For $t>1$ one has $G<2$. Use $R=1+(G-1)x$ up to 1. The derivative of $D$ has the sign of $4+3(G-1)x>0$. For $1<x\le t$ take $R=Gx^d$, $d=\log(2/G)/\log t>4$ by $Gt^4<2$. This makes $D$ strictly decreasing and the first crossing occurs at $t$. Continue $D=D(t)(t/x)^2$ above $t$. Finally $t=1,G=2$ is realized by $R=1+x$ up to 1 and $D=x^{-2}$ above. These integrable examples need no secondary peaks.

## What shape information would suffice?

The exact criterion for $t\ge1$ is $R(x)<2$ for all $0<x<1$. Strict increase of $R$ up to the peak suffices when $G\le2$, for example if $xD'(x)<4D(x)$ throughout that interval. Unimodality of $D$ does not imply this slope inequality. Nor need $R$ dip below 1. For $D=2x^4/(1+x^8)$ one has $G=2$ and $R=1+x^8$. Even for $1<G<2$ the construction with $t>1$ has $R>1$ everywhere.

A uniform uncertainty envelope makes the test conservative. If $0<R_-\le R\le R_+$ and each bound starts below 2, the first threshold times satisfy $t(R_+)\le t(R)\le t(R_-)$ using the infimum of $\{R\ge2\}$ and infinity for an empty set. This follows by inclusion and needs no monotonicity. For positive $D_-\le D\le D_+$ and $G_-\le G\le G_+$ one may take $R_\pm=G_\pm x^4/D_\mp$ at a common fixed frequency normalization. If the normalized ratio has log-slope at least $m>0$ throughout a bracket containing both first passages, and the sup error in log ratio there is at most $\epsilon$, integration between the crossings bounds the error in $\log t$ by $\epsilon/m$. A local slope estimate without exclusion of earlier crossings is insufficient.

## Corrections to the empirical record

The review found Protocol III versus I values of 0.275 versus 0.438 and 1.001 versus 0.560, and an earlier positive slope. The old 0.27–0.36 claim also misses 0.395. I cannot supply the per-state spectra, Lanczos samples, commands and seeds required to validate those tables. Neither a common extraction across 33 states nor cutoff/switch robustness has been established. Tables 1–6, their regressions and the hard-coded check 7 are withdrawn in full. The replacement checker uses only the analytic examples above. No empirical trend is used to choose a rule or claimed here.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005991/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15267#issuecomment-8229978756) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/da26c8e04a0ea1ef5a8578549023f4668a1b2acf/problems/soft-matter/PC-005991-glass-quartic-cutoff-boson-peak) · [Sources and checks](README.md)
