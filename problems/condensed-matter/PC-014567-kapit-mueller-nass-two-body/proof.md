# PC-14567 · Spin-resolved all-momentum tests of a proposed six-state manifold at filling 4/3

**Partial result.** These are finite projected-band spectra. I withdraw the size-robust phase identification, the N=4 six-lowest-singlets statement and the gapped-manifold interpretation at flux 1/2.

The new calculations remove the spin-interchange restriction, cover every magnetic momentum at N=8 for both fluxes, and repeat the small-system test at N=4. They confirm the ordering raised in review.

## Controlled size and flux comparison

Use the earlier two-spin projected Kapit–Mueller band and spin-independent density interactions, at zero twist and filling \(N/N_\phi=4/3\). Model indices in the output are 0 for pure on-site U=1, 1 and 2 for minimum-image inverse-cube interactions of unit amplitude with U=2 and 5 respectively, and 3 for U=1 with nearest-neighbour repulsion 0.6. For eight bosons use four of each species and a 2 by 3 magnetic momentum mesh. Build the band on a 2 by 2 or 3 by 2 cell, respectively. A spin-zero-projection calculation sees every integer-spin multiplet, with one representative per multiplet. The Hamiltonian commutes with spin because it acts on total density. No parity projection is applied in these tests.

[New output](spin.txt) gives the three lowest Ritz levels in each sector, the spin Casimir and the norm of each eigenpair residual. Sorted across sectors, the entries below give energies 3, 4 and for the six-singlet cases also 6 and 7, counting momentum multiplicities.

|flux|model|E3|E4|E6|E7|
|---|---|---|---|---|---|
|1/4|0|0.665295|0.707422| | |
|1/4|1|7.847412|7.977789| | |
|1/4|2|9.856652|10.118861| | |
|1/4|3|2.803858|2.869869| | |
|1/6|0|0.470856|0.475475|0.475475|0.480035|
|1/6|1|5.431328|5.446539|5.446539|5.479497|
|1/6|2|6.868535|6.870955|6.870955|6.925049|
|1/6|3|1.806612|1.808066|1.808066|1.827274|

At 1/4 the fourth through sixth levels have spin Casimir 2. At 1/6 the first six have Casimir zero. Even there, for pure on-site interactions the internal width 0.004619 is comparable to the exterior gap 0.004560. The stronger dipolar example is much better isolated. The maximum reported residual for the N=8 runs is below \(5\,10^{-11}\). This tests approximate eigenpairs, not a rigorous exclusion of missed eigenvalues. Changing flux also changes the aspect ratio. The previous N=12 square at 1/4 cannot establish persistence in light of this N=8 result.

## Other sizes

The [N=4 unrestricted comparison](four.txt) at 1/3 finds three lowest singlets and intervening spin-one levels for all four interactions. In particular for U=5 the first levels are 5.628737 and 6.035659, with the second singlet group at about 6.5359 as noted by the reviewer. Selecting the singlets first discarded a lower excitation. At half flux, the [archived](verification_output.txt) nearest- and next-nearest example with couplings 0.325 and 0.20 has splitting 0.03708 and gap 0.00780. Its width exceeds the gap by a factor 4.75. No claim of a well-isolated multiplet is made on that evidence.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014567/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13421#issuecomment-8203459379) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/07d8cb3a8c0589e6d4b53749b625cc1b0c5138d1/problems/condensed-matter/PC-014567-kapit-mueller-nass-two-body) · [Sources and checks](README.md)
