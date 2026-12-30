# PC-14569 · Multiplicity-resolved finite-torus spectroscopy of hard-core Kapit–Mueller bosons

**Partial result.** These are numerical low-level diagnostics for four finite tori. They establish neither topological order nor a thermodynamic gap, a full adiabatic connection or a universal flux threshold.

The old representative-sector calculation missed multiplicities. The new grid driver uses the same C++ solver with every sector and four levels requested per sector. It supersedes the parameter-window claims and includes the 4 × 5 and flux 1/3 checks.

## Counting prescription

Use the hard-core occupation basis with unprojected Kapit–Mueller hopping, magnetic Bloch torus and zero twists as implemented by KM_HC_SCAN_CPP in [verify_all.py](verify_all.py). The parameters are first, second and third shell density interactions, followed by the dipolar strength. The new entry point [grid.py](grid.py) imports this exact kernel and replaces the old suite selections. It requests the four lowest levels from each momentum sector with hopping cutoff \(10^{-4}\), solver tolerance \(10^{-7}\) and iteration limit 125.

Sort the union of these lists, **keeping repeated energies**. Four levels per block suffice for the first four global energies if correctly resolved, since any omitted level has at least four predecessors in its own block. The fifth and sixth printed levels are ancillary and are not guaranteed by this argument. The three-level spread is \(s=E_3-E_1\), the separation is \(g=E_4-E_3\) with one-based indices. A printed ratio 999 flags \(g\le10^{-12}\), not a finite estimate of s/g. Sector multiplicity is retained but a single starting vector need not resolve an exact intrablock degeneracy. Some runs reached the iteration limit. These are Ritz diagnostics without residual enclosures.

At flux 1/6 the historical Suite 5A retained (3,0) without (0,3). Sorting the representatives alone gave ratios near 3.04 and 2.90. At (−0.8,1.2,1.2) the actual returned list starts with (3,0) and (0,3) tied to displayed precision, then (0,0) at 0.001447 above the lowest level and the next level at 0.046853. Hence \(g=0.045406\). Counting a single representative changes both numerator and denominator. At (−0.8,1,1) the corrected pair is (0.010096,0.041980).

## Scope of the scan

[All 20 records](grid.txt) include the low levels, momentum labels, spreads and separations. In the six-particle 6 × 6 scan with second and third couplings one, the ratios at first coupling −0.50, −0.70, −0.75, −0.80, −0.85, −0.90, −1.00 are respectively 3.3444, 0.5258, 0.3586, 0.2405, 0.1600, 0.1138, 0.2841. At first coupling −0.80, common couplings 0.60 and 0.80 give 0.4755 and 0.3685. Using (1,0.5) gives 11.0897. These points replace the old table, including withdrawal of the untested −0.20 row. No rectangle between samples is inferred.

* Flux 1/5, 5 × 6, N=6, (−0.6,0.9,0.6) gives s=0.069287, g=0.008251. This point alone cannot support the previous low-flux statement.
* Flux 1/3, 6 × 4, N=8, (−0.9,1.4,1) has a third/fourth tie at displayed precision.
* Flux 1/2, 4 × 5, N=10, zero and pure unit second-shell interactions have unresolved separations. Unit first-shell repulsion and pure dipolar strength 2 instead give 0.4099 and 0.3977. Their apparent low triples contain (0,0), (0,2), (0,3). The mixed point (−0.8,1,1) gives 17.9537. These numbers do not determine the charge pattern.

A quantitative condition for local continuation is available if eigenvalue bounds are later obtained. If each of four energies has absolute error at most h and a perturbation has operator norm at most d, Weyl's inequality gives a true separation at least \(g-2(h+d)\) and spread at most \(s+2(h+d)\). Thus a strict spread smaller than the separation persists for \(h+d<(g-s)/4\). The nominal budget at the sharpest quoted point is about 0.01099. No h of this quality is certified here.

The earlier soft-core interpolation used selected sectors and discrete points only. It does not rule out crossings in other sectors or between samples. The previous analytic projections likewise cannot prove a gap. No global conclusion from those arguments is retained.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014569/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14423#issuecomment-8212802495) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/e2ffa307ece47b6edf9238a4b3ca61e167e71611/problems/condensed-matter/PC-014569-hardcore-kapit-mueller-moore-read) · [Sources and checks](README.md)
