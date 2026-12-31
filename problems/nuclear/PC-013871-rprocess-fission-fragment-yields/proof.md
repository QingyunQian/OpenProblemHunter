# PC-13871 · Exact joint mass-window conditions and attainable bounds at fixed neutron loss

**Partial result.** Mass accounting for binary events under neutron loss only. No calibration of decay probabilities, astrophysical channel dependence or final network abundances is claimed.

The contribution beyond the primary tables and Vassh et al. (2020) is the conditional allocation bound applied here. The former independent inequalities missed the joint constraint. I withdraw the full-solution and uncertainty claims.

## Coupled constraints

For ordered final integer masses $L,H$, set $S=A_p-\nu=L+H$ and $D=H-L$. Membership in both [105,110] and [150,165] holds exactly when
$$
D\equiv S\pmod2,\qquad
\max(S-220,300-S)\le D\le\min(S-210,330-S).
$$
Indeed substitute $2L=S-D,\ 2H=S+D$. This excludes (108,166), since D=58 exceeds 330−274=56. Eventwise ν is required. Substituting a mean multiplicity into an indicator is unjustified.

## Sharp allocation envelope

Fix an integer loss $0\le\nu<40$ and a primary pair $m,A_p-m$. If the first fragment ends in the light window, the possible final light masses lie in the integer intersection
$$
[\max(105,m-\nu,S-165),\min(110,m,S-150)].
$$
For any integer there, assigning $m-L$ neutrons to the first fragment and the remainder to the second realizes the pair. The gap between the two final windows is at least 40, so the initially heavier fragment cannot become the light member. No event is double counted. Sum the per-fission primary yields over masses with a nonempty intersection to get the exact maximum within this allocation model. The minimum sums masses for which every feasible split succeeds. It is zero in the examples below because the light window has width five and all the tested losses exceed five (the supplied pairs can accommodate the loss). Independent choices on each primary pair achieve both envelopes. The statement conditions on imposing the same multiplicity on the supplied primary distribution, without a measured mass–multiplicity correlation.

|parent|ν=16|ν=20|ν=30|ν=36|
|---|---:|---:|---:|---:|
|291Pu|.28733|.43424|.73296|.76508|
|286Cm|.29915|.39819|.61323|0|
|304Cm|0|0|.60878|.80241|

The fragment yields sum to two within $5\,10^{-9}$ and complementary mass yields agree to rounding. The bounds ignore energy costs, actual evaporation probabilities and charge evolution.

## Corrections to interpretation

SSP-FRDM, BSM-2D and GEF-MC in the archive are illustrative hand-parameterized prescriptions. The last is not the GEF code. Large laboratory discrepancies prevent assigning a theoretical uncertainty to their spread. The illustrative BSM-2D rare-earth yield drops from .255 to .245 for 291Pu and from .259 to .245 for 286Cm at 0 and 10 MeV in Suite 4. These are about 3.9% and 5.4%, invalidating the old universal range. No excitation dependence is inferred from the published primary table.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013871/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15477#issuecomment-8232346558) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/61d1410e889581c10330102e498f5c7101af2cbf/problems/nuclear/PC-013871-rprocess-fission-fragment-yields) · [Sources and checks](README.md)
