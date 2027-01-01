# Research log for PC-14609

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The resolvent at negative spectral parameter has a contraction expansion even at silicon contrast. Two trace-square factors make closed vector scattering paths summable. Polynomial approximation on the bounded resolvent spectrum then transfers the estimate to the physical frequency window.

## Verification

Using the inverse permittivities gives contrast parameter 299/349. The two transverse modes give the factor 1/(4π) in the trace of A². Bounding two factors in trace-square norm removes any need for a trace of A itself. The polynomial coefficient sum grows at most as 3B times 7^m, and the weighted series with total order 200n dominates this growth. The result requires actual multipoint statistics as input.

## Scope

The bound is designed for convergence and can require many correlations for fine resolution. It neither evaluates the network statistics numerically nor identifies the DOS ratio with the direct transmission factor. Pointwise recovery requires additional regularity.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014609/)

[1] Scheffold et al., [arXiv:2204.07774](https://arxiv.org/pdf/2204.07774), direct reflection discussion, Eq. (4) and Fig. 4(c).

[2] Aguilar Uribe et al., [Strong suppression of the photonic density of states in three-dimensional disordered silicon networks](https://arxiv.org/abs/2609.00432).

## Prior work on this problem

The 2022 paper uses a phenomenological direct-reflection factor. The later 3D study reports strong DOS suppression. No matching solution was found in the issue search.
