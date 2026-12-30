# PC-12425 · Research record

This record documents both the initial submission work (retrospective summary with UTC checkpoint times) and Revision 1 (accompanied by the full redacted Revision-1 AI session trajectory). It omits private paths, hosts, unrelated tasks, and credentials.

## Initial submission (2026-12-29)

* 2026-12-29 04:16–04:18 UTC. Read the official statement and searched for three-particle finite-volume conditions, crossed nucleon exchange and left-hand-cut approaches. Checked Section 4 and Appendix B of Hansen, Romero-López and Sharpe. Their Figure 2 identifies the required four-body intermediate state. Distinguished it from a cut in particle–bound-state scattering.
* 04:18–04:20 UTC. Examined the time-ordered cut decomposition, vacuum dressing and the massive scattering limit. Obtained the two crossed denominators and selected a real box mode giving pair invariant 17.25, between the angular branch points.
* 04:20:56 UTC. Ran the verifier with SymPy and NumPy on a remote CPU. The direct cubic transition calculation gave -0.0005260333729. The symbolic endpoints, determinant, reduced roots, projected inverse and transition equation passed.
* 04:21–04:22 UTC. Wrote the inverse and energy-filtered scattering map, including the higher-threshold condition for replacing kernel sums and the need for explicit lower channels. The finite check is a collinear section, without a physical spectrum fit.

## Revision 1 (2026-12-29, addressing reviewer feedback)

* Narrowed the claim status from `full solution` to `partial result` (a formal real-momentum Hamiltonian construction and quantization framework) across the title, `README.md`, `proof.md`, and issue metadata, explicitly distinguishing the formal construction from an unperformed numerical lattice-QCD $N\pi\pi$ extraction.
* Added a dedicated section in `proof.md` specifying an illustrative minimal low-order finite-parameter ansatz for the $3\to 3$, $3\to 4$, and $4\to 4$ blocks of $U_L$ in maximal-isospin $N\pi\pi$ ($I=5/2$), detailing bare couplings, UV-cutoff-dependent counterterms, truncation orders, and the four-stage workflow from finite-volume levels via $\det_C[1 - U_L(E)G_{0,L}(E)] = 0$ to the infinite-volume amplitude via $T = U + U G_0 T$ (including Faddeev/AGS rearrangement and one-body pole residues), while stating plainly that executing this numerical fit and solving the coupled continuum integral equations for physical spin-$1/2$ $N\pi\pi$ remain open.
* Extended `verify.py` with a symbolic $4\times 4$ Dirac propagator time-ordered decomposition check in metric $(+---)$ and a toy nonzero-$(U_{33}, U_{34}, U_{44})$ finite-parameter check on the 6+55 collinear scalar section confirming $\det(E - D - U_L) = \det(E - D)\det(1 - U_L G_{0,L})$, exact recovery of $c_3 = 0.150000000000$ from a below-threshold level, and the coupled $T = U + U G_0 T$ resolvent identity. Re-ran `verify.py` remotely and saved fresh output to [check.txt](check.txt).

The problem and prior work are linked in [README.md](README.md). The verifier and its [captured output](check.txt) are included for independent review.

## Second revision · 2026-12-30

Removed the unmatched four-body mass shift from the low-order ansatz. Kept the shifted matrix only as a separate stress test. Checked the moving bare isobar denominator directly by eliminating the auxiliary state for five momenta.
