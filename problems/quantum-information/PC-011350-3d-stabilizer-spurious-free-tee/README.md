# PC-11350: Spurious-Free Entropy Partitions for Three- and Higher-Dimensional Stabilizer Codes

## Overview

This directory contains a complete, self-contained solution and exact verification suite for Physics Commons problem **PC-11350** (*Spurious-free entropy partitions for three-dimensional stabilizer order*), resolving the higher-dimensional generalization left open by Han et al. (2026) (`arXiv:2604.27053`).

### Main Results

1. **Theorem 1 (Spurious-Free $D$-Dimensional Concave Spherical Shell, $D \ge 2$):**
   For any prime $p$ and any $D$-dimensional translation-invariant Lagrangian Pauli stabilizer code $\mathfrak{C} = (\mathbb{Z}^D, P, L)$ over $\mathbb{F}_p$ with mobile excitations ($\dim_{\mathrm{Krull}} Q^k(\mathfrak{C}) \le 0$ for all $0 \le k \le D-2$, class $\mathcal{C}_D^{\mathrm{mob}}(p)$), the conditional mutual information on an anisotropic $D$-dimensional **concave spherical shell** $A \cup B \cup C \cong S^{D-1} \times I$ inside a contractible $D$-ball $\Omega$ equals exactly
   $$I(A:C|B) = \ln |Q^0(\mathfrak{C})|$$
   whenever $L_\perp \ge L_\perp^{\min}(\mathfrak{C})$, $t \ge t^{\min}(\mathfrak{C})$, and $L_x \ge L_x^{\min}(\mathfrak{C}, L_\perp) = \max(2 L_S(\mathfrak{C}) + 2r + 2 r q (3 L_\perp)^{D-1} + 1,\; 2 L_S(\mathfrak{C}) + 2r + r_0 + 1)$.
   - Eliminates all spurious topological entanglement entropy (sTEE) from trivial, SPT, linear/planar/fractal SSPT, and 3D Clifford QCA states (including the Williamson–Dua–Cheng 3D BCC cluster state, 3D plaquette planar SSPT, 3D fractal SSPT, 3D RBH 1-form SPT, and Haah–Fidkowski–Hastings three-fermion Walker–Wang QCA): $I(A:C|B) = 0$.
   - Extracts the exact point-charge invariant $h \ln p$ for $h$ copies of $D$-dimensional bosonic or fermionic $\mathbb{Z}_p$ toric codes (including the non-CSS Chen–Kapustin 3D fermionic toric code) arbitrarily coupled to trivial/SSPT/QCA decorations via finite-depth Clifford circuits or Clifford QCAs.
   - Recovers Theorem 1 of Han et al. (2026) at $D = 2$ ($\frac{1}{2} I(A:C|B) = \ln \mathcal{D}$) with a unified, resolution-native proof.

2. **Theorem 2 (Algorithmic Generator Criterion & Necessity of Codimension-1 Concavity):**
   Membership in $\mathcal{C}_D^{\mathrm{mob}}(p)$, $|Q^0(\mathfrak{C})|$, explicit Frobenius chain homotopies, and geometric thresholds are algorithmically computable directly from the Laurent-polynomial stabilizer generator matrix $\sigma$ via Gröbner bases and syzygies. Moreover, full codimension-1 concavity in all $D - 1$ transverse directions is necessary: in 3D, a 1D-concave solid torus still suffers spurious $I = 1 \ln 2$ on the 3D plaquette planar SSPT, whereas the 3D concave spherical shell gives $I = 0$.

3. **Theorem 3 (Universal Lower Bound for Foliated and Fracton Codes):**
   For *any* Lagrangian Pauli stabilizer code (without assuming $\dim_{\mathrm{Krull}} Q^k \le 0$), the same local partition obeys $I(A:C|B) \ge \ln |Q^0_{\mathrm{mob}}(A, C; D_{\mathrm{in}})|$, cleanly detecting intrinsic long-range entanglement scaling in stacked 2D toric codes ($2 L_z \ln p$), the 3D X-cube model ($(4 L_{\mathrm{cap}} - 1)\ln 2$, complemented by cubic wireframe $1 \ln 2$), and Haah's cubic code ($\Omega(L_{\mathrm{cap}} - L_x)\ln 2$).

### Relation to Prior Submissions

This full solution supersedes prior accepted partial submission `#10276` (Grade C, global 3-torus noncontractible loop/slab MIs restricted to CSS cubic edge toric codes with a supplied disentangling circuit certificate) and prior non-accepted submission `#6644` (3D frame partition restricted to $x$-confined ancillary factors).

## Files

| File | Description |
| :--- | :--- |
| `proof.md` | Complete, self-contained mathematical proof of Theorems 1–3, Lemmas 2.1, 3.1, 3.3, 3.4, 5.1, and Propositions 3.2, 4.1. |
| `verify_all.py` | Standalone pure Python 3 verification script (standard library only) executing 5 exact algebraic and numerical suites. |
| `verification_output.txt` | Exact verbatim stdout produced by `python3 -I -B verify_all.py`. |
| `log.md` | Chronological research and verification log, including dead ends encountered and resolved during proof construction. |

## Reproduction

Run the complete standalone verification suite with any standard Python 3 interpreter (no third-party packages required):

```bash
python3 -I -B verify_all.py
```

The script verifies all 5 suites (exact Gram-matrix vs. 3-torus nullspace cross-check, exact Laurent-polynomial Frobenius chain homotopies, 17 3D $\mathbb{Z}_2$/$\mathbb{Z}_3$ stabilizer models, 4D $S^3 \times I$ models, and foliated/fracton scaling) and ends with `ALL CHECKS PASSED`.
