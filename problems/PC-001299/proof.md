# A signed cutoff diagnostic and a source-dominance test for the MMS1 cyclotron interval

[PC-1299 · Observational attribution of kinetic-scale fluctuations to cascade transfer or plasma instabilities](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1299) · Partial result

## A measurable diagnostic

Take the 77 s MMS1 interval beginning 2016-01-12 at 07:24:28 used in the cited paper. Let $J(f)$ denote the reported average ion perpendicular work after high-pass filtering the electric field at $f$. Use pW per cubic metre. Subtraction gives $J(0.2)-J(0.9)=8.043-0.1736=7.8694$. If each endpoint is uncertain by at most $e$, this contrast is robustly positive for $e<3.9347$. Correlated errors can be handled by bounding the difference directly.

Under the null of nonnegative co-spectral work and nested nonnegative real filter responses the expected curve is nonincreasing. The smallest uniform correction to achieve such ordering is
$$e_*=\tfrac12\max_{i<j}(J_j-J_i)_+.$$
Necessity follows by comparing a pair. Sufficiency follows by choosing at each index the largest later or current value minus $e_*$. The maximum rise occurs from 0 to 0.001 Hz. It implies a minimum discrepancy of 0.2185 in the full table. The subtable from 0.1 Hz up requires zero correction. Low-frequency leakage, phase response and finite-record edges must be bounded before interpreting a reversal as physical drive. In particular the low-cutoff reversal is below the inverse record duration in frequency. This test supplies no instability detection on its own.

## Conditional attribution

For a resolved positive-energy wave band use mean power densities. Let $C$ be net nonlinear inflow from the cascade, $G$ gross particle drive into the band, $D$ gross particle damping and $S$ the sum of wave storage rate and outward spatial transport, with other sinks explicitly removed. Require $C,G,D\ge0$. Then
$$J_{\rm net}=D-G,\qquad C=S+J_{\rm net}.$$
A work measurement cannot distinguish $(D,G)$ from $(D+x,G+x)$. For independently bounded $J_{\rm net}\in[j_-,j_+]$, $S\in[s_-,s_+]$ and $G\in[g_-,g_+]$ with $j_-\ge0$, sharp bounds on $C-G$ are
$$[\max(0,j_-+s_-)-g_+,\ j_++s_+-\max(0,g_-)]$$
provided the ordered boxes are feasible, i.e. $j_++s_+\ge0$ and $g_+\ge\max(0,g_-)$. Intersect the gross-drive interval with the nonnegative axis before taking endpoints. Choose endpoint sums or a zero crossing for $C$, then set $D=J_{\rm net}+G$. Thus an interval crossing zero leaves the attribution ambiguous. For the measured contrast, **if** other species, field components and filter-to-mode corrections are negligible and $S=0$, a drive bound below 7.8694 would put local net nonlinear convergence above gross drive in this partition at central values.

A measurement design needs simultaneous ion and electron distributions and fields, wave-vector and polarization separation, and a multispacecraft energy-flux divergence estimate. In a weak-growth positive-wave-energy model independently estimate $G$ by summing $2W_k(\gamma_{ks})_+$ over resolved driving species or beams using linear response about measured distributions. Compute $D$ from the negative parts with the same partition. Bound nonlinear and transport errors by comparison with independently measured scale flux and budget closure. Positive parts of noisy velocity pixels alone cannot replace species-resolved growth. Apply the test to these matched quantities. The printed controls keep net work fixed and vary a known input drive across the dominance threshold with uncertainty of one unit in that drive.

## Interpretation

Net convergence is nonlinear inflow minus outflow in the specified band, location and averaging window. Equal additions to inflow and outflow leave it unchanged, just as equal additions to gross drive and damping leave net work unchanged. This comparison cannot recover gross cascade inflow or the origin of waves that may have propagated into the volume. Changing the species or beam partition can change gross drive. The two assigned budgets are algebraic examples of the test. Independent physical validation of the budget terms and their mapping to the MMS1 filter contrast remains open.

## Scope

The cutoff difference is a filter contrast. It is neither an ideal spectral bin nor an independent cascade measurement. The published ion-work curve by itself cannot certify the dominant wave source. The control budgets are constructed cases.

## Sources

- [Direct observation of ion cyclotron damping in the magnetosheath, Figs. 7–8 and Methods](https://www.nature.com/articles/s41467-024-52125-8)
- [Figure 8 source data, Zenodo 13207412 (CC BY 4.0, work rates converted to pW per cubic metre)](https://doi.org/10.5281/zenodo.13207412)
