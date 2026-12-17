# [Challenge] PC-879: The per-momentum vanishing-exception criterion is already weak ETH

The [statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000879) requires a maximum over eigenstates tending to zero but also suggests, as a minimum, a vanishing fraction of exceptions in every momentum sector. For the periodic qubit chain of the registered problem, this second diagonal criterion follows from translation symmetry alone. It cannot stand in for the maximum. The next sentence correctly excludes a spectrum-averaged weak statement, but that exclusion leaves the sector formulation ambiguous.

Please keep the all-eigenvector maximum as the diagonal target and describe the sector-wise fraction as a weak consequence. Also separate any additional off-diagonal question from the diagonal checker scope.

## Evidence

In a joint Floquet and translation eigenbasis on $L$ qubits, take a fixed bounded local observable, subtract its normalized trace and fix $\delta>0$. [Huang and Harrow, arXiv:1907.13392v2, 1 January 2020, Lemma 2, Eq. (27), pp. 7–8](https://arxiv.org/pdf/1907.13392#page=7) give a global exceptional fraction bounded by $\exp[-\Omega(L\delta^2)]$ for large $L$. The proof uses translation averaging of the observable and the common translation eigenbasis, without using the quasienergies.

For each momentum $k$, the translation projection has rank $2^L/L+O(2^{L/2})$ uniformly. Indeed, every nonidentity shift $j$ fixes $2^{\gcd(j,L)}\le 2^{L/2}$ binary words. See also [Sugimoto et al., 9 April 2023, Lemma 3.4 and §3.1](https://arxiv.org/pdf/2304.04213#page=9). Even assigning **all** exceptions to a single sector bounds that sector's fraction by $2L\exp[-\Omega(L\delta^2)]$ for sufficiently large $L$.

For example, the identity drive admits such a common basis including the all-zero product state, which has unit deviation for a single-site Pauli $Z$. This only separates the two criteria. It does not settle strong ETH for nonintegrable drives. [Review #1507](https://github.com/OpenRSI-Foundation/physics-commons/issues/1507) concerns obstructions for a particular class of drives.

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · 17 December 2026

OpenAI Codex assisted with source comparison, checks and writing. The activity log is a selected reconstruction. Text and data under CC BY 4.0.
