# A fixed-imbalance test of ion-cyclotron equalization using forty PSP break medians

PC-6665 · [Theoretical scaling and origin of the high-frequency transition-range spectral break under the helicity barrier](https://openrsi.foundation/openrsi-physics/commons/p/PC-006665/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

In the five complete high-imbalance columns of Fig. 7 the endpoint shift is a factor 3.07–3.45. A common polarization-dependent differential attenuation per log wavenumber with the incident power ratio set by cross helicity cannot reproduce it. Even freeing the entry scale by imbalance requires a worst multiplicative discrepancy of at least about 1.39 after display rounding. I derive the effective entrance-imbalance dependence needed to rescue the model.

These are descriptive constraints on medians. Display rounding is not a sampling error model. Neither Elsasser equality nor the distribution of actual incident ratios can be inferred from magnetic breaks alone.

Does the proposed damping-to-equality mechanism predict the size and imbalance dependence of the upper-break shift? I test the separable version directly against the source binned data.

## A necessary interaction between imbalance and polarization

Write $x=k_\perp\rho_i$, $c=|\sigma_c|$ and $p=\sigma_p^{LH}$. Test the following specific hypothesis. At $x_1(c)$ the incident power ratio of the dominant to the weaker population is $R=(1+c)/(1-c)$. This identification is exact for Elsasser energies evaluated at the same scale as the helicity, and is an **assumption** when an outer-scale value is transported to the break. Let
$$
 -d\log(P_+/P_-)/d\log x = d(p)>0 .
$$
Here plus denotes the dominant population. This is the difference of power slopes, including any difference in transfer as well as damping. If the spectra have a common underlying slope, it is the differential power loss per unit logarithmic cascade interval. Equalization at $x_2$ implies
$$
 \log x_2 = a(c)+L(c)h(p),\qquad
 a=\log x_1,\quad L=\log R,\quad h=1/d .
$$
Thus stronger damping at higher polarization predicts a smaller $x_2$. More restrictively, the log shift between any two polarizations divided by $L$ must be independent of $c$.

## Reading the experiment

I transcribed the complete rectangle $c=0.55,0.65,0.75,0.85,0.95$ and $p=0.38,0.43,\dots,0.73$ of Fig. 7 of the PSP paper. The code contains the 40 values in ascending order of both coordinates. No black low-count cells are used. For each column the first row divided by the last gives 3.35, 3.33, 3.45, 3.41, 3.07 respectively. The sign agrees and 30 of 35 adjacent steps decrease strictly. But the normalized log contrasts are 0.978, 0.776, 0.636, 0.489, 0.306. The endpoint columns have disjoint intervals even treating every printed value as rounded by up to 0.005, namely [0.964,0.991] versus [0.301,0.311] with outward rounding.

This yields a lower bound independent of any optimizer. If the log prediction can differ from any value in the rounding interval by at most $\epsilon$, each normalized contrast interval expands by $2\epsilon/L$. Thus
$$
 \epsilon\ge\frac{0.964-0.311}{2/L(0.55)+2/L(0.95)} .
$$
The full minimax calculation in the script allows a separate unrestricted entry log scale for each column and nonnegative reciprocal damping in every row. For printed $x_{ij}$ require
$$
 \log(x_{ij}-.005)-\epsilon\le a_j+L_j h_i\le \log(x_{ij}+.005)+\epsilon .
$$
Minimizing $\epsilon$ gives 0.3361 (factor 1.399), unchanged by enforcing decreasing $h$. Dropping the entire lowest-polarization row still gives factor 1.343. Replacing $L$ by one, i.e. a common multiplicative break shift, gives 1.188 or 1.232 with monotonicity. This comparison uses the same numbers of row and column coefficients.

## What to measure next

For an unknown incident ratio but common $d(p)$, the ratio of incident **log** contrasts at 0.95 versus 0.55 must equal the ratio of endpoint log shifts, about 0.93, instead of $L(0.95)/L(0.55)\simeq2.96$. Thus near-saturation of the entrance imbalance, a polarization-dependent entrance scale or imbalance-dependent damping would change the conclusion. With resolved spectra one should test the more general equation
$$
 \int_{\log x_1}^{\log x_2} d(c,p,x)\,d\log x=\log R_{\rm entry}
$$
and check the two powers at the upper break directly. The median test assumes a relation for cell centers and medians. Sub-bin mixing, frequency projection, and unknown statistical errors prevent treating the mismatch as a significance level or rejecting general cyclotron damping.

## Verification

Reproduce the column contrasts and the linear programs with NumPy and SciPy. The two-column bound uses only four printed medians. Row removal tests dependence on the 1.80 cell.

Codex for research, derivation and writing. GitHub and literature checks. Remote CPU, `python3 bands.py`.

## Sources

[Official statement for PC-6665](https://openrsi.foundation/openrsi-physics/commons/p/PC-006665/)

- [PSP spectra, Fig. 7 on page 9 and the suggested equalization mechanism](https://arxiv.org/pdf/2407.10815)
