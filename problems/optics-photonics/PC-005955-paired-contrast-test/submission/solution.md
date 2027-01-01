# PC-5955 · What the paired W1 spectra exclude and a sharp minimum return fraction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physical origin of left-right out-coupler chiral contrast asymmetry in quantum-dot photonic crystal waveguides](https://openrsi.foundation/openrsi-physics/commons/p/PC-005955/)

**Partial result**

Reading Fig. S5(b) by peak heights gives contrasts about +0.92 and −0.56. A gray gain alone fails under the equal-line mirror model. Source imbalance and a coherent return both fit. The minimum incoherent return is not a bound on this sample because Fabry–Perot interference was observed.

The numerical ranges propagate graphical resolution only. The source does not supply raw count likelihoods for the plotted dot, and peak ratios are not area ratios without comparable widths.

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
Only in this incoherent model the S5(b) ordering requires **larger left-end return**, which washes out the right contrast. A passive device bound $r_{\max}$ rules this mechanism out if $b/a<(1-r_{\max})/(1+r_{\max})$. Same-sign nonzero contrasts exclude it directly. Equality of both magnitudes permits symmetric returns. The lower bound extends by a limit to one dark contrast, requiring unit return and thus special care with out-coupling.

## How to use the ensemble

For dots sharing a narrow wavelength bin and the same effective returns, the matrix with rows $(C_L,-C_R)$ has rank at most one with proportional columns of the same sign. A weaker bound for varying returns uses only a histogram of $\Delta=a-b$. Every bin with lower edge $h>0$ requires maximum return at least $h/(2-h)$ because $a\le1$. Count errors can be incorporated without fitting the source brightness. Conditional on the total at a port, independent Poisson line counts have success probability $(1+C_j)/2$. Simultaneous binomial intervals for all ports yield conservative exclusions by minimizing the bound over each rectangle. Spectral overlap or uncertain background instead requires the joint spectral fit covariance. The qualitative S5 ordering alone supplies no numerical return coefficient.

## Testing the published plot

Use arXiv:2305.11082, supplementary Fig. S5, page S7 of the supplement. With increasing-wavelength ordering the normalized blue peaks are about $(1,0.04)$ and red $(0.28,1)$ at roughly 915.2 and 915.6 nm. I use the curve heights, with independent weak-to-strong ratio brackets $[.02,.06]$ and $[.26,.30]$ (about 2.5 pixels either way at a rendered 126-pixel unit height). Those are visual sensitivities, not count confidence intervals. They estimate line areas only for comparable shapes and widths after background subtraction.

The contrasts are then $+0.923$ (0.887 to 0.961) and $-0.563$ (−0.587 to −0.538). The difference of magnitudes is about 0.361 (0.299 to 0.422). The source-only fit gives line-strength ratio 2.65 (2.08 to 3.87) and $D=0.809$ (0.763 to 0.865). The two ratio endpoints enter the log odds monotonically, so evaluating the four corners suffices. The nominal minimal incoherent power return is 0.243 (0.203 to 0.282). **It does not constrain the physical W1 returns.** Section S2, Fig. S2 reports Fabry–Perot resonances.

For example let the right termination be matched and use only a coherent return from the left. Choose $D=C_L$ and write $l,r$ for the blue and red weak fractions. With in-phase amplitudes at both lines and a gray right-port scale, the right weak-to-strong amplitude ratio is $(\sqrt l+\rho)/(1+\rho\sqrt l)$. Thus $\rho=(\sqrt r-\sqrt l)/(1-\sqrt{lr})$ and a power return of 0.136 (0.092 to 0.194) fits, below the putative minimum. This is an allowed two-line phase example, not a measurement of the facet phase. With arbitrary differential phases or a second reflecting facet the degeneracy increases.

My reading of Fig. S5(a) in successive five-percentage-point bins starting at zero is 22, 17, 15, 12, 13, 8, 2, 2, 4, 1, 3, 1, 1, 0, 1. Of about 102 dots, 36 fall at or above 20 points and 15 at or above 30. Bin edges alone put the mean between 15.1 and 20.2 percentage points. These are descriptive read-offs, subject also to uncertainty of bar heights and the authors' contrast convention. The plot lacks the per-dot signed pairs needed to check the rank constraint. A pure gray gain predicts no spread in true contrast differences, but the separate contributions of noise, line imbalance and reflection cannot be identified from this histogram.

Run [digitized.py](../digitized.py) to propagate these readings. No spectra have been synthesized as data.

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
