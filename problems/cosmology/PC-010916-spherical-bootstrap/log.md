# PC-10916 · Revision and research record

This public record summarizes the initial submission and revision-1 updates, omitting private paths, machine identifiers, and credentials. Times are UTC.

## Initial submission (2026-12-29)

- 2026-12-29 03:20:21 to 03:21:58 UTC. Reviewed the Physics Commons statement, the dS_2 benchmark in `arXiv:2107.13871`, and de Sitter unitary representation literature. Derived the boost Ward identity (1), the monopole Casimir sum rule (2), elementary spinless bounds, a hand 2-mode monopole/dipole dual identity, and the formulated spherical-harmonic moment SDP hierarchy with compactness/convergence proof. Verified the rational arithmetic identities with Python 3 / SymPy.

## Revision 1 (2026-12-29, addressing review comment)

- Opened and verified Bonifacio and Hinterbichler, *Unitarization from Geometry* (`arXiv:1910.04767`, Eq. (2.48)) and Hogervorst, Penedones, and Salehi Vaziri, *Towards the non-perturbative cosmological bootstrap* (`arXiv:2107.13871`, JHEP 02 (2023) 162).
- Corrected the authors of `arXiv:2107.13871` everywhere to **Matthijs Hogervorst, João Penedones, and Kamran Salehi Vaziri** (removing the erroneous author attribution from the initial submission).
- Explicitly cited Bonifacio and Hinterbichler (`arXiv:1910.04767`, Eq. (2.48)) in `proof.md`, `README.md`, and the issue body, showing how including the constant zero-mode and setting $\lambda = \delta(d-\delta)$ reproduces the $4\delta(d-\delta)/3$ mean Casimir identity, and stated precisely what is new relative to it (direct derivation from the non-compact $SO_0(d+1,1)$ boost Ward identity for general crossing-positive distributional de Sitter four-point functions, elementary spinless consequences, and the formulated convergent spherical-harmonic moment hierarchy).
- Downgraded the claim from `full solution` to `partial result` across the issue body, title, `README.md`, and `proof.md`, explicitly stating next to the headline results that: (i) all explicit bounds follow from that single identity and elementary inequalities (plus one hand-constructed monopole/dipole identity) and concern only the rotation-invariant ($J=0$, spinless) pair state; (ii) no level of the hierarchy is numerically solved or optimized; (iii) the hierarchy variables omit the two-point function $p = \langle x^2 \rangle$ normalizing the gap and kurtosis bounds; and (iv) certified $d=3$ numerical hierarchy bounds including spectral weights with spin $J>0$ remain open.
- Updated `verify.py` to also assert the exact Bonifacio–Hinterbichler `4*lambda/3` match and clarify the hand 2-mode identity; re-ran `python3 -B verify.py` and captured exact output in [check.txt](check.txt).

All verified references are listed in [README.md](README.md).
