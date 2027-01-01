# PC-5955 · What the paired W1 spectra exclude and a sharp minimum return fraction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physical origin of left-right out-coupler chiral contrast asymmetry in quantum-dot photonic crystal waveguides](https://openrsi.foundation/openrsi-physics/commons/p/PC-005955/)

**Partial result**

A frequency-flat port gain cannot produce unequal contrast magnitudes. I construct two different mechanisms reproducing the same four line intensities for opposite-sign contrasts, derive the least incoherent return fraction consistent with each pair, and give a cross-dot rank test and a field-reversal separation.

The published mirror and asymmetric examples permit qualitative falsification. I have no calibrated four-line counts per dot for a quantitative population fit and cannot assign a unique microscopic cause. The return bound assumes incoherent, polarization-independent intensity feedback.

## A test against the reported observations

In [the W1 study](https://arxiv.org/abs/2305.11082), Fig. 3(f–i) contains near-mirror pairs, whereas [supplement §S6, Fig. S5](https://journals.aps.org/prresearch/supplemental/10.1103/PhysRevResearch.6.L022065/Supplementary.pdf#page=9) describes a dot with stronger left contrast and a distribution of asymmetries across dots. Under equal source lines and mirror launch, a gray collection efficiency at either end cancels from its contrast. Even a different arbitrary gray efficiency for every dot and port gives a point mass at zero asymmetry before counting errors. This fits the mirror limit and cannot generate the S5(b) departure as a systematic effect. The significance of departures requires photon and background errors.

## Two exact inversions

Use background-subtracted positive line areas, keeping the same transition ordering at both ports. Put $z_j=\operatorname{atanh} C_j=\tfrac12\log(I_{j+}/I_{j-})$. With line strengths proportional to $e^{\pm u}$ and launch fractions $(1\pm D)/2$ to the left, reversed to the right,
$$
u=(z_L+z_R)/2,\qquad D=\tanh[(z_L-z_R)/2].
$$
Thus the required line-strength ratio is $e^{z_L+z_R}$. Independent gray scales fit both sums exactly. This construction works also for same-sign pairs. In particular a common unknown strength imbalance cannot fit a collection with differing $z_L+z_R$.

Alternatively assume equal source strengths. Define $r_R$ as the fraction of initially right-going power that returns into the left-going mode at the dot, including the round trip loss, and define $r_L$ analogously. Summing incoherent paths, left areas are proportional to
$$
\frac{1\pm D+r_R(1\mp D)}{2(1-r_Lr_R)}.
$$
The right expression exchanges L and R and reverses $D$. Therefore
$$
C_L=D\frac{1-r_R}{1+r_R},\qquad C_R=-D\frac{1-r_L}{1+r_L}.
$$
For opposite nonzero signs set $a=\max |C_j|$, $b=\min |C_j|$. Every $d=|D|\in[a,1]$ gives a solution, with opposite-end returns $(d-|C_j|)/(d+|C_j|)$ and gray port scales fixed by the sums. Both returns increase with $d$, hence
$$
\min\max(r_L,r_R)=(a-b)/(a+b).
$$
In particular the S5(b) ordering requires **larger left-end return**, which washes out the right contrast. A passive device bound $r_{\max}$ rules this mechanism out if $b/a<(1-r_{\max})/(1+r_{\max})$. Same-sign nonzero contrasts exclude it directly. Equality of both magnitudes permits symmetric returns. The lower bound extends by a limit to one dark contrast, requiring unit return and thus special care with out-coupling.

## How to use the ensemble

For dots sharing a narrow wavelength bin and the same effective returns, the matrix with rows $(C_L,-C_R)$ has rank at most one with proportional columns of the same sign. A weaker bound for varying returns uses only a histogram of $\Delta=a-b$. Every bin with lower edge $h>0$ requires maximum return at least $h/(2-h)$ because $a\le1$. Count errors can be incorporated without fitting the source brightness. Conditional on the total at a port, independent Poisson line counts have success probability $(1+C_j)/2$. Simultaneous binomial intervals for all ports yield conservative exclusions by minimizing the bound over each rectangle. Spectral overlap or uncertain background instead requires the joint spectral fit covariance. The qualitative S5 ordering alone supplies no numerical return coefficient.

## A separating intervention

Let transitions be labeled by helicity, not increasing wavelength. Assume reversing the field exchanges their frequencies, leaves helicity-specific pumping and launch unchanged and that the port transfer depends only on frequency. Then
$$
z_j^{(\pm B)}=u+s_j\operatorname{atanh}D\ \pm w_j,\qquad s_L=1,\quad s_R=-1 .
$$
Half differences identify differential spectral transfer, while the half sums feed the first inversion. A common field-induced change in population can still confound the port-even part, so verify line strengths in a separate collection direction. Gray reflected mixing does not in general enter as $w_j$ and should be tested independently by end reflectometry or controlled attenuation. If resolved Fabry–Perot fringes indicate coherent paths, the intensity sum used above is invalid. Thus a favorable four-line fit by itself does not identify the origin.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005955/)

- [Measured W1 spectra](https://arxiv.org/abs/2305.11082)
- [Supplementary measurements](https://journals.aps.org/prresearch/supplemental/10.1103/PhysRevResearch.6.L022065/Supplementary.pdf#page=9)
