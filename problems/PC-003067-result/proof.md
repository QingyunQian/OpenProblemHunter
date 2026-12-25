# Exact coarse-grained pilot-wave entropy across inflation and a pulsed reheating stage

Two interacting spectator fields with either conformal or minimal curvature coupling, specified inflation and a prescribed sign-switched reheating pump. The cells are the four field-sign quadrants of one real mode pair.

In the original conformal example the $`1/a^2`$ interaction cancels the scale dependence in canonical coordinates. The entropies equal flat switched oscillators. Inflation lasts only $`\log(1+\pi/2)\simeq0.94`$ e-folds and $`k=1`$ only reaches the Hubble scale at its end. In a new minimally coupled example $`k=1/2`$ exits and re-enters. At coupling 0.15 the final entropy is 0.04223 nats versus 0.07207 in its flat control. Both reheating stages are prescribed spectator couplings without an inflaton or a decay model. The finite-time residue is positive for the given unequal initial variance factors.

## Model and cells

Use conformal time $`\eta`$ in units where the chosen comoving wave number is one. For $`-\pi/2\le\eta\le0`$ take $`a=1/(1-\eta)`$, then $`a=(1+\eta/2)^2`$ until $`4\pi`$. This joins de Sitter to a matter-like coherent-oscillation epoch with continuous $`a,a'`$. Two real massless conformally coupled scalars have an added potential density $`g h(\eta)\phi_1\phi_2/a^2`$. This is a prescribed bilinear background coupling, realizable in the spectator approximation by a homogeneous external pump. Take $`h=1`$ in inflation. During reheating alternate $`+1,-1`$ for half-periods of length $`\pi/2`$, four periods in total. For $`g>1`$ there is finite-duration tachyonic amplification on the chosen mode. The quadratic approximation is used only for the given time interval.

In a periodic box resolve one real cosine mode of each field. In canonical coordinates $`q_i=a\phi_{i,k}`$ the conformal curvature term cancels the expansion mass after a total derivative. The Hamiltonian on the pair is

```math
H=\tfrac12(p_1^2+p_2^2+q_1^2+q_2^2)+gh q_1q_2.
```

Other modes factorize and are integrated out. The time-dependent canonical phase from the rescaling supplies the usual dilation term if using unscaled fields. It has no effect on the sign cells. Put $`x_\pm=(q_1\pm q_2)/\sqrt2`$. Start in $`\pi^{-1/2}\exp[-(x_+^2+x_-^2)/2]`$, independent of the pump strength. Take independent zero-mean actual configurations with variances $`4/2,1/2`$ in these two coordinates, Gaussian in both. The cells are the four quadrants in $`(q_1,q_2)`$, fixed also in physical field signs.

## Flow and probabilities

Let $`u_\pm`$ solve $`u''+(1\pm gh)u=0`$ with $`u=1,u'=i`$ at the start. The Gaussian solution has quadratic logarithm $`i u'x^2/(2u)`$ on each axis by substitution. The Wronskian $`\operatorname{Im}(\bar u u')=1`$ fixes the Born variance $`|u|^2/2`$ and prevents zeros. Guidance gives $`x'=\operatorname{Re}(u'/u)x`$, so **all** configurations scale by $`|u|`$ on that axis. The actual variance factors relative to Born remain four and one.

Write $`z=|u_+|/|u_-|`$. Same-sign cells mean $`|x_+|>|x_-|`$. By the angular uniformity of standardized independent Gaussians their combined probabilities are

```math
P=2\arctan(z)/\pi,\qquad Q=2\arctan(2z)/\pi
```

under Born and actual sampling respectively. Each sign-related partner gets half by inversion. Hence the requested entropy in nats is

```math
D=Q\log(Q/P)+(1-Q)\log((1-Q)/(1-P)).
```

For any finite-time evolution with finite piecewise coefficients $`0<z<\infty`$, so $`Q>P`$ and the residue is strictly positive. More generally for diagonal initial variance multipliers $`r_\pm>0`$, replace two by $`\sqrt{r_+/r_-}`$. Equal multipliers hide all nonequilibrium from these cells. In a limit where $`z`$ tends to zero or infinity the divergence vanishes even for unequal fixed multipliers. The fine-grained entropy stays $`(4-1-\log 4)/2`$ for the example by invertibility.

## Coupling dependence

For a segment of length $`l`$ and squared frequency $`s`$, propagate $`(u,u')`$ by

```math
\begin{pmatrix}c&d\\-sd&c\end{pmatrix},\quad c=\cos(\sqrt s\,l),\qquad d=\sin(\sqrt s\,l)/\sqrt s.
```

Continue analytically to $`s\le0`$. At the end of inflation this gives $`|u_\pm|^2=c_\pm^2+d_\pm^2`$. For reheating multiply the negative-pump matrix on the left of the positive-pump matrix and take its fourth power. This formula gives the full parameter dependence without a sampling approximation.

| $`g`$ | End inflation | End reheating |
|---|---|---|
| 0 | 0.086433 | 0.086433 |
| 0.5 | 0.095378 | 0.013202 |
| 0.9 | 0.090123 | 0.034772 |
| 1 | 0.088150 | 0.043906 |
| 1.2 | 0.083961 | 0.064229 |

The inflationary entropy initially rises for some couplings. Across the sampled positive couplings the final residue rises as the ratio of amplified widths falls toward unity. This is an effect of the chosen coarse cells and pump sequence. The transfer matrices vary analytically through $`s=0`$, so the finite-time entropy has no singular transition there.

## A minimally coupled mode that exits and re-enters

Change both curvature couplings to minimal, choose $`k=1/2`$ and begin at $`\eta=-15`$. Keep the same scale-factor laws, the interaction density $`g h(\eta)\phi_1\phi_2/a^2`$, the same Gaussian in the **canonical** variables and their nonequilibrium variance multipliers at that initial time. This is a specified finite-time preparation. Inflation now spans $`\log16`$ e-folds. Since $`aH=a'/a`$ equals $`1/(1-\eta)`$ then $`2/(\eta+2)`$, this mode exits at $`-1`$ and re-enters at $`2`$. The comoving box is chosen to include that wave number.

Integration of the kinetic cross term by parts now leaves a mass term $`-a''/a`$. Put $`x=\eta-1`$ during inflation and $`x=\eta+2`$ afterwards, so both segments have $`a''/a=2/x^2`$. On any constant-pump interval the width mode obeys
```math
 u''+(s-2/x^2)u=0,\qquad s=1/4\pm g h .
```
For $`s\ne0`$, take $`u=f'-f/x`$ where $`f''+s f=0`$. Then $`u'=-s f-u/x`$ gives the inverse at the first endpoint. Use the constant-frequency matrix above on $`(f,f')`$ and transform back at the second endpoint. At $`s=0`$ propagate with the exact basis $`x^2,1/x`$. Match $`u,u'`$ at all switches including the change of origin, since $`a,a'`$ are continuous. The resulting Wronskian is one in the convention $`\operatorname{Im}(\bar u u')=1`$, so no finite-time width vanishes. The earlier Gaussian flow and cell-probability formulas still apply.

|g|first Hubble crossing|end of inflation|after two pump periods|after four periods|flat control after four|
|---|---|---|---|---|---|
|0|0.086433|0.086433|0.086433|0.086433|0.086433|
|0.05|0.093632|0.089479|0.091686|0.091406|0.073277|
|0.15|0.095091|0.085798|0.038661|0.042234|0.072071|
|0.25|0.007147|0.005254|0.001755|0.001693|0.019972|
|0.30|0.002606|0.001933|0.000415|0.000492|0.003276|

The control drops only $`-2/x^2`$, with the same $`k`$, duration, initial conditions and switching times. Expansion can enhance or suppress the final coarse entropy relative to that control. These comparisons include the full evolving canonical widths. They do not isolate a universal effect of Hubble crossing. Neither example computes decay of an inflaton or thermalization of the background.

## Context and sources

The coupled oscillator study 2205.13701 motivates the question. Here the coupling is embedded in an expanding spectator model, switched by a homogeneous pump during reheating. The solution tracks both coarse probabilities analytically. I found no prior submission on this card.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3067) · [arXiv 2205.13701](https://arxiv.org/abs/2205.13701)
