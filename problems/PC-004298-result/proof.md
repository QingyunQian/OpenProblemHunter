# An interrupted-sweep width with separate departure and settling certificates

Quantify a reproducible finite-window width for both projectors, including recrossings, temporal uncertainty, readout-resolution limits, threshold sensitivity, and loss of identifiability.

Using the exact infinite-sweep asymptotic references on the $`h=1/256`$ stop grid ($`T=64`$, converged across $`T\in\{32,48,64,96,128\}`$), the nominal $`10\%`$ diabatic and instantaneous-energy widths at $`r=4`$ are $`5.488`$ and $`11.137`$ in sweep units (at $`r=1`$, $`6.121`$ and $`2.715`$). Under experimentally realistic population error budgets $`e=10^{-3}`$ and $`10^{-2}`$ (alongside the high-precision benchmark $`e=5\cdot10^{-5}`$), the energy basis loses contrast identifiability above $`r_{\max}^{(E)}=2.374`$ and $`0.909`$ (vs $`4.282`$ at $`e=5\cdot10^{-5}`$), whereas the diabatic basis has no contrast ceiling at large $`r`$ (limited only by the sweep window) and instead loses identifiability at small coupling below $`r_{\min}^{(D)}=0.0155`$ and $`0.175`$ (making $`r=0.1`$ unresolved in D at $`e=10^{-2}`$).

## Measurement and width function

Let $`x=t\sqrt{v/\hbar}`$, $`g=|\Delta|/\sqrt{\hbar v}`$, $`r=g^2`$. Assume positive coupling by a fixed basis phase. Use independent preparations in the lower eigenstate at $`-T`$, here $`T=64`$ (verified for convergence against $`T=32,48,96,128`$). For larger couplings increase $`T`$ so $`T\gg g`$. At each desired stop make a sudden measurement of the negative Z population or rotate the instantaneous **upper** eigenstate onto the readout port. Use separate identical sweeps and include all outcomes. In scaled units solve

```math
i\psi'=(xZ+gX)\psi/2,\qquad y_D=|\psi_2|^2,\quad y_E=|\sqrt{(1+x/E)/2}\psi_1+\sqrt{(1-x/E)/2}\psi_2|^2,\quad E=\sqrt{x^2+r}.
```

Let the stop grid step be $`h`$ with indices $`0,\dots,m`$ on $`[-T,T]`$. To avoid finite-$`T`$ endpoint-oscillation artifacts in the diabatic tail—where $`y_D(x)`$ oscillates around its limit with amplitude $`O(\sqrt{P_{\rm LZ}(1-P_{\rm LZ})}\sqrt{r}/x)`$ (for example, $`|y_D(64)-(1-e^{-\pi/2})|\approx 5.65\cdot10^{-3}`$ at $`r=1`$, which made single-endpoint widths at $`T=32`$ depend on $`T`$ by up to $`0.6`$ sweep units)—define the departure and settling thresholds relative to the exact infinite-sweep asymptotic references:

```math
y_{D,-\infty}=0,\quad y_{D,+\infty}=d_D=1-e^{-\pi r/2},\qquad y_{E,-\infty}=0,\quad y_{E,+\infty}=d_E=e^{-\pi r/2}.
```

For relative threshold $`\alpha\in(0,1/2)`$ (baseline $`\alpha=0.10`$) and tolerance shift $`q`$, define

```math
a_\alpha(q)=\min\{j:|y_j-y_{-\infty}|>\alpha d+q\},\qquad b_\alpha(q)=\max\{j:|y_j-y_{+\infty}|>\alpha d+q\}.
```

Report $`W_\alpha(r,P)=h\max(0,b_\alpha(0)-a_\alpha(0)+2)`$ for the selected projector. This spans from the last grid point of the initial contiguous tolerance run to the first point of the final contiguous run, so all intervening Stueckelberg oscillations are included without fitting a sigmoid. If an experiment does not assume a calibrated value of $`r`$ for $`y_{+\infty}`$, one either averages $`y_D`$ over a late-time settling window or adds the finite-$`T`$ tail bound to the reference error budget (which enlarges $`q`$ to $`(2+2\alpha)e+\delta_{\rm tail}`$ when using noisy single-stop endpoints).

## Convergence in $`T`$ and discretization error

With the asymptotic references above and stop grid $`h=1/256`$ (internal midpoint step $`l=1/1024`$), every diabatic nominal width at $`\alpha=0.10`$ is strictly identical across $`T\in\{32,48,64,96,128\}`$ for all $`r\in\{0.1,0.5,1,2,4,8,16\}`$:

- $`r=0.1`$: D = `8.332`, E = `0.684` (identical for $`T=32,48,64,96,128`$)
- $`r=0.5`$: D = `7.086`, E = `2.191` (identical for $`T=32,48,64,96,128`$)
- $`r=1`$: D = `6.121`, E = `2.715` (identical for $`T=32,48,64,96,128`$)
- $`r=2`$: D = `4.980`, E = `5.098` (identical for $`T=32,48,64,96,128`$)
- $`r=4`$: D = `5.488` (identical for $`T=32\dots128`$), E = `11.121` ($`T=32`$), `11.133` ($`T=48`$), `11.137` ($`T=64,96,128`$)
- $`r=8`$: D = `7.531` (identical for $`T=32\dots128`$)
- $`r=16`$: D = `10.656` (identical for $`T=32\dots128`$; compare the adiabatic limit $`8g/3=10.667`$)

On $`|x|\le 25`$, the finite-$`T`$ preparation difference $`\max|y_{T=64}-y_{T=128}|`$ is below $`7.8\cdot10^{-6}`$ across all $`r\le16`$ (below $`3.2\cdot10^{-6}`$ for $`r\le4`$).

The code exponentiates the midpoint Hamiltonian with internal step $`l`$. In its interaction picture the perturbation is $`uZ/2`$ conjugated by midpoint evolution, $`|u|\le l/2`$. The constant-matrix odd term integrates to zero; the conjugated $`Z/2`$ changes at rate at most $`g/2`$, giving first-order error at most $`gl^3/24`$. Higher Dyson terms sum to at most $`e^{l^2/8}(l^2/8)^2/2`$. Multiplying by $`2T/l`$ bounds the state norm error by unitarity (and hence pure-state probability error). At $`T=64, l=1/1024, g\le 4`$ this rigorous bound is below $`2.1\cdot10^{-5}`$ apart from roundoff, and empirical step refinement between $`l=1/256`$ and $`l=1/1024`$ agrees to better than $`2\cdot10^{-4}`$ (and $`l=1/512`$ vs $`l=1/1024`$ agrees to better than $`10^{-7}`$).

## Resolution, identifiability limits, and realistic readout budgets

If every measured population $`y_j`$ has simultaneous error at most $`e`$ (statistical plus systematic plus preparation residual), then relative to exact asymptotic references every threshold residual $`|y_j-y_{\pm\infty}|-\alpha d`$ shifts by at most $`e`$, bracketing the ideal grid width strictly between $`W_\alpha(q=+e)`$ and $`W_\alpha(q=-e)`$. Use the conservative reporting rule

```math
\alpha d > 2.4\,e \qquad \text{(at }\alpha=0.10\text{, } d > 24\,e\text{)},
```

which keeps the tightened threshold $`\alpha d - e > 1.4\,e > 0`$ well away from zero (and remains strictly positive even under empirical-endpoint perturbation $`q=(2+2\alpha)e`$ for $`\alpha\le 0.2`$). On $`M`$ stops with $`N`$ independent shots per stop, Hoeffding guarantees simultaneous statistical error at most $`e_{\rm shot}=\sqrt{\log(2M/\delta)/(2N)}`$ with failure probability at most $`\delta`$. For failure probability $`\delta=0.05`$ on the full $`T=64, h=1/256`$ grid ($`M=32769`$ stops):

- $`e=5\cdot10^{-5}`$ requires $`N\approx 2.82\cdot10^9`$ shots/stop (high-precision numerical benchmark; $`2.68\cdot10^9`$ at $`T=32`$).
- $`e=10^{-3}`$ requires $`N\approx 7.04\cdot10^6`$ shots/stop ($`4.92\cdot10^6`$ on a targeted $`[-16,16], h=1/16`$ grid of $`M=513`$ stops).
- $`e=10^{-2}`$ requires $`N\approx 7.04\cdot10^4`$ shots/stop ($`4.92\cdot10^4`$ on $`M=513`$ stops), directly achievable on superconducting or trapped-ion platforms.

Add systematic errors to $`e_{\rm shot}`$. If timing jitter is bounded by $`s`$ and the projector tracks the actual stop, add $`gs/2`$ for D and $`s/(2g)`$ for E (from the commutator with the fixed projector and the derivative of the moving projector). To certify continuous-time intervals between stops, inflate by the same Lipschitz constants times $`h/2`$ and expand endpoints by $`h/2`$.

At $`\alpha=0.10`$, the contrast rule $`d>24e`$ yields explicit identifiability limits in both bases:

- **Energy basis E** ($`d_E=e^{-\pi r/2}`$): identifiable only for $`r < r_{\max}^{(E)}(e) = \frac{2}{\pi}\ln\frac{1}{24e}`$:
  - $`e=5\cdot10^{-5}`$: $`r_{\max}^{(E)}=4.282`$
  - $`e=10^{-3}`$: $`r_{\max}^{(E)}=2.374`$
  - $`e=10^{-2}`$: $`r_{\max}^{(E)}=0.909`$
- **Diabatic basis D** ($`d_D=1-e^{-\pi r/2}`$): contrast fails at **small** coupling $`r \le r_{\min}^{(D)}(e) = -\frac{2}{\pi}\ln(1-24e)`$:
  - $`e=5\cdot10^{-5}`$: $`r_{\min}^{(D)}=0.0008`$
  - $`e=10^{-3}`$: $`r_{\min}^{(D)}=0.0155`$
  - $`e=10^{-2}`$: $`r_{\min}^{(D)}=0.175`$ (so $`r=0.1`$ is unresolved in D while resolved in E).
  At **large** coupling, $`d_D\to 1`$ so D has **no contrast ceiling** ($`r_{\max}^{(D)}=\infty`$ when the sweep half-window scales as $`T\gg\sqrt{r}`$). At a fixed window $`T`$, requiring the initial tolerance run to remain nonempty inside $`[-T,T]`$ ($`y_D(-T)=\frac{1}{2}(1-T/\sqrt{T^2+r})<\alpha d_D-e`$) imposes only a geometric window limit $`r_{\max}^{(D)}(T,e)\approx T^2[(1-2(\alpha-e))^{-2}-1]`$, which at $`T=64,\alpha=0.10`$ is $`2302`$, $`2272`$, and $`1996`$ for $`e=5\cdot10^{-5}, 10^{-3}, 10^{-2}`$.

### Widths and brackets across readout error budgets ($`T=64, h=1/256, \alpha=0.10`$)

| $`r`$ | D nominal | D ($`e=5\cdot10^{-5}`$) | D ($`e=10^{-3}`$) | D ($`e=10^{-2}`$) | E nominal | E ($`e=5\cdot10^{-5}`$) | E ($`e=10^{-3}`$) | E ($`e=10^{-2}`$) |
|---|---|---|---|---|---|---|---|---|
| 0.1 | 8.332 | 8.328 to 8.336 | 7.801 to 9.188 | unresolved | 0.684 | 0.684 to 0.684 | 0.684 to 0.691 | 0.645 to 0.730 |
| 0.5 | 7.086 | 7.086 to 7.090 | 7.062 to 7.570 | 5.777 to 9.098 | 2.191 | 2.184 to 2.191 | 2.168 to 2.207 | 1.977 to 2.395 |
| 1 | 6.121 | 6.121 to 6.121 | 6.102 to 6.145 | 5.914 to 7.402 | 2.715 | 2.711 to 2.715 | 2.684 to 2.742 | unresolved |
| 2 | 4.980 | 4.980 to 4.980 | 4.961 to 5.000 | 4.797 to 5.184 | 5.098 | 5.090 to 5.109 | 4.898 to 5.301 | unresolved |
| 4 | 5.488 | 5.488 to 5.492 | 5.461 to 5.516 | 5.223 to 5.773 | 11.137 | 10.129 to 12.176 | unresolved | unresolved |
| 8 | 7.531 | 7.527 to 7.535 | 7.480 to 7.582 | 7.039 to 8.066 | unresolved | unresolved | unresolved | unresolved |
| 16 | 10.656 | 10.656 to 10.664 | 10.586 to 10.734 | 9.961 to 11.453 | unresolved | unresolved | unresolved | unresolved |

Notice how realistically sized error budgets produce qualitative jumps whenever $`\alpha d\pm e`$ crosses an oscillation crest (for instance, D at $`r=0.5`$ widens asymmetrically from `[7.062, 7.570]` at $`e=10^{-3}`$ to `[5.777, 9.098]` at $`e=10^{-2}`$, and D at $`r=1`$ jumps upward to `7.402` at $`e=10^{-2}`$).

### Sensitivity to the relative threshold $`\alpha`$ ($`T=64, h=1/256`$, nominal and $`e=10^{-3}`$ bracket)

| $`r`$ | D ($`\alpha=5\%`$) | D ($`\alpha=10\%`$) | D ($`\alpha=15\%`$) | E ($`\alpha=5\%`$) | E ($`\alpha=10\%`$) | E ($`\alpha=15\%`$) |
|---|---|---|---|---|---|---|
| 0.1 | 16.816 [14.918, 19.648] | 8.332 [7.801, 9.188] | 5.371 [4.742, 6.016] | 0.938 [0.930, 0.949] | 0.684 [0.684, 0.691] | 0.531 [0.531, 0.535] |
| 0.5 | 14.582 [14.277, 15.340] | 7.086 [7.062, 7.570] | 4.793 [4.762, 4.812] | 2.695 [2.668, 2.723] | 2.191 [2.168, 2.207] | 0.793 [0.785, 0.797] |
| 1 | 12.707 [12.070, 12.758] | 6.121 [6.102, 6.145] | 4.137 [4.125, 4.152] | 4.016 [3.945, 4.086] | 2.715 [2.684, 2.742] | 2.438 [2.418, 2.465] |
| 2 | 9.672 [9.629, 9.719] | 4.980 [4.961, 5.000] | 2.340 [2.328, 2.352] | 6.781 (unres.) | 5.098 [4.898, 5.301] | 4.043 [3.930, 4.867] |
| 4 | 8.527 [8.473, 8.590] | 5.488 [5.461, 5.516] | 3.449 [3.426, 3.473] | 13.547 (unres.) | 11.137 (unres.) | 9.520 (unres.) |
| 8 | 11.723 [11.582, 11.855] | 7.531 [7.480, 7.582] | 5.477 [5.445, 5.508] | (unres.) | (unres.) | (unres.) |
| 16 | 16.516 [16.328, 16.711] | 10.656 [10.586, 10.734] | 7.828 [7.781, 7.867] | (unres.) | (unres.) | (unres.) |

Lowering $`\alpha`$ from $`10\%`$ to $`5\%`$ roughly doubles D widths in the weak/intermediate regime (where the tail envelope decays as $`1/x`$) and tightens the contrast requirement $`d > 2.4 e/\alpha`$ by a factor of $`2`$ (making E at $`r=2`$ unresolved at $`e=10^{-3}`$). Raising $`\alpha`$ to $`15\%`$ drops earlier oscillation lobes—causing sharp non-smooth reductions such as D at $`r=2`$ (`4.980` to `2.340`) and E at $`r=0.5`$ (`2.191` to `0.793`)—while relaxing the contrast ceiling in E.

## Interpretation

For an infinite sweep the two contrasts tend to $`1-e^{-\pi r/2}`$ and $`e^{-\pi r/2}`$. In the adiabatic limit D tracks $`(1+x/E)/2`$, giving width $`g(1-2\alpha)/\sqrt{\alpha(1-\alpha)}`$ (specifically $`8g/3\approx 2.667 g`$ at $`\alpha=0.10`$, $`4.129 g`$ at $`\alpha=0.05`$, and $`1.960 g`$ at $`\alpha=0.15`$) when endpoints are far enough. Thus a strong-coupling time remains sharply measurable in D even at $`e=10^{-2}`$, while a width normalized to the exponentially small adiabatic excitation probability in E becomes unidentifiable above $`r_{\max}^{(E)}(e)`$. Conversely, in the sudden regime ($`r\ll 1`$) E remains high-contrast and sharp while D loses contrast below $`r_{\min}^{(D)}(e)`$. Absolute transient excitation above a noise floor is a different observable.

## Context and sources

Time-resolved sweeps and basis dependence are established in 1007.1326, 2203.16348 and Vitanov's quant-ph/9811066. I define an asymptotic-referenced finite-grid width with separate departure and settling certificates, verify $`T`$-convergence across $`T\in\{32,48,64,96,128\}`$, and propagate simultaneous readout and timing errors across realistic experimental error budgets and threshold choices.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4298) · [arXiv 1007.1326](https://arxiv.org/abs/1007.1326) · [arXiv 2203.16348](https://arxiv.org/abs/2203.16348) · [arXiv quant-ph/9811066](https://arxiv.org/abs/quant-ph/9811066)
