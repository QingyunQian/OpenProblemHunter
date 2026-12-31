# PC-13871 · Exact joint mass-window conditions and attainable bounds at fixed neutron loss

**Partial result.** Mass accounting for binary events under neutron loss only. No calibration of decay probabilities, astrophysical channel dependence or final network abundances is claimed.

The second review identified a yield cutoff and rescaling in the selected CSV. I recomputed the full table from the unmodified Mumpower et al. archive, retaining all printed entries. The result concerns conditional allocation bounds, with no claim of calibrated reaction or abundance predictions.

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


## Complete primary tables and an independent cumulative check

Let $a=\max(105,S-165)$ and $b=\min(110,S-150)$. If $a>b$ both bounds vanish. Otherwise the primary masses that can succeed are precisely $[a,b+\nu]$, since $m=L+j$ with $a\le L\le b$ and $0\le j\le\nu$. Those forced to succeed form $[a+\nu,b]$, interpreted as empty if reversed. If $F(t)$ sums all tabulated fragment yields with mass at most $t$, the upper envelope is $F(b+\nu)-F(a-1)$ and the lower one is $\max(0,F(b)-F(a+\nu-1))$. The data support allows all tested splits under the mass-only constraint. This is a conditional kinematic calculation, without charge-specific constraints on available neutrons.

[windows.py](windows.py) sums the full printed decimal entries by primary mass. The three members of the [Mumpower et al. archive](https://matthewmumpower.com/media/datasets/mumpower_frldm_ascii.zip) are under ascii_table. No threshold or rescaling is applied.

| member | rows | rows below 0.00002 | raw sum |
|---|---:|---:|---:|
| frldm_Z094A291.dat | 616 | 124 | 1.999999986950 |
| frldm_Z096A286.dat | 591 | 118 | 2.000000045690 |
| frldm_Z096A304.dat | 685 | 148 | 2.000000026822 |

Complementary mass sums agree exactly in the supplied decimals. Their totals differ slightly from two due to printed precision. Retaining them as printed gives these upper bounds per event, rounded only for display.

| parent | ν=16 | ν=20 | ν=30 | ν=36 |
|---|---:|---:|---:|---:|
| 291Pu | 0.28732 | 0.43420 | 0.73286 | 0.76496 |
| 286Cm | 0.29915 | 0.39816 | 0.61314 | 0.00000 |
| 304Cm | 0.00000 | 0.00000 | 0.60865 | 0.80227 |

The full [results](windows.txt) include both envelopes at all losses 0 through 39. For each supported mass the code checks the expressions above against every individual integer split. For each parent and loss it checks the total again by the cumulative formula. The former selected CSV was truncated and rescaled. It is retained solely for historical code and never read by this verifier. The published primary model has no excitation dependence here and gives no calibrated neutron loss law.

## Corrections to interpretation

SSP-FRDM, BSM-2D and GEF-MC in the archive are illustrative hand-parameterized prescriptions. The last is not the GEF code. Large laboratory discrepancies prevent assigning a theoretical uncertainty to their spread. The illustrative BSM-2D rare-earth yield drops from .255 to .245 for 291Pu and from .259 to .245 for 286Cm at 0 and 10 MeV in Suite 4. These are about 3.9% and 5.4%, invalidating the old universal range. No excitation dependence is inferred from the published primary table.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013871/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15477#issuecomment-8241417692) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/a33b5e65bd62bb6819b73589d093ac8ff9fa1015/problems/nuclear/PC-013871-rprocess-fission-fragment-yields) · [Sources and checks](README.md)
