# [Challenge] PC-3072: Missing factor of 2 in the open-chain AKLT boundary projectors excludes the AKLT scar tower and collapses the kernel to two charges

### Problem

PC-3072

### Challenge type

Statement is ambiguous or differs from its source

### Description

In `PC-3072` (*Single-lift decomposition of local Hamiltonians in the AKLT scar algebras*), the bulk three-site scar subspace is defined from the standard orthonormal spin-1 basis $\{|+\rangle, |0\rangle, |-\rangle\}$ fixed by the two-site spin-2 AKLT projector $P_{S=2}$, whose $S^z = 0$ multiplet state is $|T_{2,0}\rangle = \frac{1}{\sqrt{6}}(|+-\rangle + 2|00\rangle + |-+\rangle)$ (matching Moudgalya & Motrunich, `arXiv:2209.03377`, App. D, p. 40, and `spinTwoSpace` in the registered Lean specification).

For the boundary-selected open chain, however, both the problem statement and the registered Lean specification (`leftProjector` / `rightProjector`) omit a factor of $2$ in the $S^z = 0$ boundary-selected AKLT edge vectors:

- **Current wording:** *"The left boundary projector is onto the complement of $\mathrm{span}\{|+0\rangle - |0+\rangle,\; |+-\rangle - |00\rangle,\; |++\rangle\}$, and the right one uses $|-+\rangle - |00\rangle$ in place of $|+-\rangle - |00\rangle$."*

This inherits a factor-of-2 misprint from Eq. (D19) of `arXiv:2209.03377` that contradicts the spin-2 AKLT projector and Eq. (D20) of the same paper:

1. **Non-membership in $\ker(P_{S=2})$:** Exact rational computation gives
   $$\|P_{S=2}(|+-\rangle - |00\rangle)\|^2 = \|P_{S=2}(|-+\rangle - |00\rangle)\|^2 = \frac{1}{6} \neq 0,$$
   whereas the true two-site AKLT matrix-product boundary vectors obtained from $A^+ = \sqrt{2/3}\,\sigma^+$, $A^0 = -\sqrt{1/3}\,\sigma^z$, $A^- = -\sqrt{2/3}\,\sigma^-$ (the unique gauge annihilated by $P_{S=2}$) satisfy
   $$P_{S=2}(2|+-\rangle - |00\rangle) = P_{S=2}(2|-+\rangle - |00\rangle) = 0,$$
   because $\sum_{s_1, s_2} (A^{s_1} A^{s_2})_{\uparrow\uparrow} |s_1 s_2\rangle = -\frac{1}{3}(2|+-\rangle - |00\rangle)$ and $\sum_{s_1, s_2} (A^{s_1} A^{s_2})_{\downarrow\downarrow} |s_1 s_2\rangle = -\frac{1}{3}(2|-+\rangle - |00\rangle)$ (cf. also Physics Commons' own `PC-3060` AKLT gauge).

2. **Exclusion of the open-chain AKLT scar tower and kernel collapse:** Because $|+-\rangle - |00\rangle$ and $|-+\rangle - |00\rangle$ do not lie in $\ker(P_{S=2})$, the true open-chain AKLT ground state $|\psi_{0,\uparrow\uparrow}\rangle$ (with $S^z_{\mathrm{tot}} = 1$) and its entire scar tower $\{|\psi_{n,\uparrow\uparrow}\rangle\}$ are **excluded from the common kernel** of the literal open-chain projectors. Exact diagonalization on open chains of lengths $L = 3, 4, 5, 6$ confirms:
   - **Corrected boundary projectors** (`2|+-> - |00>` and `2|-+> - |00>`): the open-chain AKLT ground state lies in the common kernel ($\|H_{\mathrm{cor}}|\psi_{0,\uparrow\uparrow}\rangle\| < 2 \times 10^{-15}$), and the common kernel has exact dimensions $2, 3, 3, 4$ matching Eq. (D20) of `arXiv:2209.03377` ($\lfloor L/2 \rfloor + 1$ for even $L$, $(L+1)/2$ for odd $L$), with $S^z_{\mathrm{tot}}$ spectra $\{1,3\}$, $\{1,3,4\}$, $\{1,3,5\}$, $\{1,3,5,6\}$ ($\ge 3$ distinct charges for all $L \ge 4$).
   - **Literal `PC-3072` boundary projectors** (`|+-> - |00>` and `|-+> - |00>`): $\|H_{\mathrm{lit}}|\psi_{0,\uparrow\uparrow}\rangle\| \in [0.316, 0.463]$, and the common kernel collapses to dimension $1$ (odd $L$, $S^z_{\mathrm{tot}} \in \{L\}$) or $2$ (even $L$, $S^z_{\mathrm{tot}} \in \{L-1, L\}$)—never containing more than **two** distinct $S^z_{\mathrm{tot}}$ charges!

3. **Trivialization of the open-chain single-lift theorem (and impact on `#438`):** Because any Hermitian operator $H \in \mathcal{A} = \mathrm{alg}(\mathcal{B}, S^z_{\mathrm{tot}})$ is diagonal in $S^z_{\mathrm{tot}}$ on a kernel with at most two distinct $S^z_{\mathrm{tot}}$ eigenvalues $\{L-1, L\}$, **every** Hermitian operator in $\mathcal{A}$—even the **non-local** operator $H_{\mathrm{nl}} = (S^z_{\mathrm{tot}})^2$—acts affinely as $(2L - 1)S^z_{\mathrm{tot}} - L(L-1)I$ on the literal open-chain kernel (residual $< 10^{-25}$), completely independent of locality! Indeed, the same missing factor of $2$ is present in `PC-3072`'s registered Lean specification (`leftProjector` and `rightProjector`), and accepted Machine-verified submission `#438` proves the open-chain branch (`open_charge_support` at L8645–8647 and `open_affine_action` at L10737–10745 of `Solution.lean`) directly by two-point linear interpolation on $\{n, n-1\}$ without using `IsLocal`, thereby never addressing the genuine open-chain AKLT scar tower (on which $(S^z_{\mathrm{tot}})^2$ has nonzero non-affine residual for all $L \ge 4$).

#### Minimal replacement wording

In the `statement` (and equivalently in `leftProjector` / `rightProjector` of the registered Lean specification), replace:

> *"The left boundary projector is onto the complement of $\mathrm{span}\{|+0\rangle - |0+\rangle,\; |+-\rangle - |00\rangle,\; |++\rangle\}$, and the right one uses $|-+\rangle - |00\rangle$ in place of $|+-\rangle - |00\rangle$."*

with:

> *"The left boundary projector is onto the complement of $\mathrm{span}\{|+0\rangle - |0+\rangle,\; 2|+-\rangle - |00\rangle,\; |++\rangle\}$, and the right one uses $2|-+\rangle - |00\rangle$ in place of $2|+-\rangle - |00\rangle$."*

(Equivalently $|+-\rangle - \frac{1}{2}|00\rangle$ and $|-+\rangle - \frac{1}{2}|00\rangle$.)

#### Unaffected scope

Accepted Machine-verified submission `#438` genuinely proves the **periodic** even-length branch (`official_periodic_target` / `bc = .periodic`, which does not involve `leftProjector` or `rightProjector`). That periodic theorem and its contributor credit should be preserved in full; only the open-boundary half is affected by the missing factor of $2$ in the problem specification and Lean checker, so the corrected open-chain AKLT single-lift question remains open.

### Evidence and references

1. **Primary source (posed):** S. Moudgalya and O. I. Motrunich, *"Exhaustive Characterization of Quantum Many-Body Scars using Commutant Algebras"*, *Phys. Rev. X* **14**, 041069 (2024), [arXiv:2209.03377](https://arxiv.org/abs/2209.03377) (Appendix D, p. 40 for the spin-2 projector $|T_{2,0}\rangle = \frac{1}{\sqrt{6}}(|+-\rangle + 2|00\rangle + |-+\rangle)$; Appendix D, p. 42, Eq. (D19) for the misprinted $|l_2\rangle = |+-\rangle - |00\rangle$, $|r_2\rangle = |-+\rangle - |00\rangle$ and Eq. (D20) for the true open-chain kernel dimension $L/2 + 1$ for even $L$, $(L+1)/2$ for odd $L$, spanned by $\{|\psi_{n,\uparrow\uparrow}\rangle\}$ and $|F\rangle$).
2. **Registered Lean specification & accepted submission:** Physics Commons issue [#438](https://github.com/OpenRSI-Foundation/physics-commons/issues/438) (Machine-verified Grade A, commit `242901817fb4` of `KangqiaoLiu/physics-commons-solutions`, `PC-3072/submission/Solution.lean`: `spinTwoSpace` at L71–77, `leftProjector` at L95–99, `rightProjector` at L101–105, `open_charge_support` at L8645–8647 proving `chainCharge s = n ∨ chainCharge s = n - 1`, `open_affine_action` at L10737–10745 proving affine action without `IsLocal`, and `official_open_target` at L10779–10785).
3. **Catalog snapshot inspected:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), `data/commons_founding.json`, entry `PC-003072`.
4. **Standalone reproduction (`verify.py`):** Exact SymPy verification of $\|P_{S=2}(|+-\rangle - |00\rangle)\|^2 = 1/6$ vs $\|P_{S=2}(2|+-\rangle - |00\rangle)\|^2 = 0$, AKLT MPS edge derivation, and exact diagonalization for $L = 3, 4, 5, 6$ confirming kernel collapse (`dim = 1, 2, 1, 2`, charges $\subseteq \{L-1, L\}$), AKLT ground-state exclusion ($\|H_{\mathrm{lit}}|\psi_{0,\uparrow\uparrow}\rangle\| \ge 0.316$), exact Eq. (D20) restoration under the factor-of-2 fix (`dim = 2, 3, 3, 4`, $\|H_{\mathrm{cor}}|\psi_{0,\uparrow\uparrow}\rangle\| < 2\times 10^{-15}$), and the non-local $(S^z_{\mathrm{tot}})^2$ witness.

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/438 (open-boundary branch only; periodic branch unaffected)

### Verbatim catalog excerpt (`742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- **id:** `PC-003072`
- **status:** `open`
- **statement:** *"On a periodic spin-1 chain of even length, form the three-site subspace spanned by applying every power of the restricted staggered raising operator Q+ = sum_j (-1)^j (S_j+)² to the four ground states of the open three-site AKLT Hamiltonian (the sum of its two spin-2 bond projectors). On each triple take Pi to be the projector onto the orthogonal complement of that subspace. Define B as the unital algebra generated by all Pi h Pi, with h Hermitian and supported on that triple. For the boundary-selected open chain, use the same bulk generators and add the compressed two-site terms at the ends. The left boundary projector is onto the complement of span{|+0>-|0+>, |+->-|00>, |++>}, and the right one uses |-+>-|00> in place of |+->-|00>. Here +, 0 and - label S^z eigenvalues 1, 0 and -1. Put A = alg(B, S_tot^z) for each boundary condition. Any element of B acts by a common scalar on the joint kernel of the projectors. For any fixed interaction range and sufficiently long chains, must every Hermitian extensive local H in A be expressible as H = c S_tot^z + K, with c real and K a Hermitian extensive local element of B? The common scalar condition applies to the entire joint kernel, including the additional invariant states when present."*
