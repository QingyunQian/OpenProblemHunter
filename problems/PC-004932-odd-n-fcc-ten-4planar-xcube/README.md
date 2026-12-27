# PC-4932 (`PC-004932`): Decomposition of the Odd-$n$ $\mathbb{Z}_n$ Four-Color-Cube Fracton Model into Ten 4-Planar X-Cube Models

**Answer:** **Yes.** For every odd integer $n \ge 3$ (prime or composite), after coarsening to the finite-index cubic sublattice $\mathcal{T}'' = \langle x^{4n}, y^{4n}, z^{4n}\rangle$ ($[\mathcal{T}:\mathcal{T}''] = 32n^3$) and adding finitely many product ancilla qudits in $|0\rangle$ and $|+\rangle$ states, the $\mathbb{Z}_n$ four-color-cube (FCC) fracton stabilizer Hamiltonian is unitarily equivalent via an explicit, strictly finite-depth, $\mathcal{T}''$-translation-invariant local $\mathbb{Z}_n$ CSS Clifford circuit (a finite product of depth-1 layers of mutually disjoint two-qudit $\mathrm{CSUM}$ gates) to a decoupled stack of:
- **10** $\mathbb{Z}_n$ 4-planar X-cube models (two mutually $X \leftrightarrow Z$ dual copies on each of the five point-intersecting 4-plane geometries $G_3 = \{x,y,z,3\}$, $G_{x^+} = \{x,y,z,x^+\}$, $G_{y^+} = \{x,y,z,y^+\}$, $G_{z^+} = \{x,y,z,z^+\}$, and $G_{111} = \{3,x^+,y^+,z^+\}$), plus
- **$32n - 40$** decoupled two-dimensional $\mathbb{Z}_n$ toric code layers per $\mathcal{T}''$ unit cell ($8(n-1)$ along each $\{100\}$ orientation and $2(n-2)$ along each $\{111\}$ orientation).

## Key Proof Ingredients

1. **Self-contained exactness proofs** of both the $\mathbb{Z}_n$ FCC $p$-modular sequence (via UFD coprimality + $\mathbb{Z}$-flatness + elementary factor-by-factor ideal intersection over $\mathbb{Q}$) and the $\mathbb{Z}_n$ 4-planar X-cube $p$-modular sequence (via the Buchsbaum–Eisenbud acyclicity criterion + explicit unimodular reduction $U_2 \epsilon^X$), valid for all integers $n \ge 2$.
2. **Exact $2n \times 2n$ channel splitting** over $R''_a = \mathbb{Z}_n[T^{\pm 1}]$ ($T = t^{2n}$) via block-upper-triangular matrices $M_1(T)$ ($\det = 2n-1 \equiv -1 \pmod n$) and $M_2(T)$ ($\det = (n-1)^2 \equiv +1 \pmod n$), peeling off all $32n - 40$ decoupled 2D toric code layers.
3. **Explicit $\mathbb{Z}[1/2]$ change-of-basis matrices** $P_{\mathrm{mat}} \in M_{40 \times 40}(\mathbb{Z}[1/2])$ (orientation block determinants $2^8$ on $x,y,z$ and $-2^4$ on $3,x^+,y^+,z^+$) and $C_{\mathrm{mat}} \in M_{20 \times 20}(\mathbb{Z}[1/2])$ ($\det = 2^{24}$), establishing an exact $R''$-module isomorphism $S_{\mathrm{FCC}}^X \cong S_{\mathrm{target}}^X$ for every odd $n \ge 3$ (and simultaneously decoupling the planon mutual statistics $\Phi_a$ into 20 independent $(\pm 4)$ pairs with zero cross-braiding).
4. **3-Shear CSS Stabilization Theorem** (valid over any commutative ring $R''$): lifts $S_{\mathrm{FCC}}^X \cong S_{\mathrm{target}}^X$ to an explicit elementary CSS symplectic transformation $\operatorname{diag}(V_1, (V_1^\dagger)^{-1})$ with $V_1 \in E_N(R'')$ a product of three block shears, directly realizing a finite-depth local $\mathbb{Z}_n$ `CSUM` Clifford circuit.

## Contents

- `proof.md` — Complete, self-contained proof of Theorem 1 and Lemmas 1–5.
- `verify_all.py` — Independent symbolic and numerical verification script (SymPy + NumPy).
- `verification_output.txt` — Captured exact verification output (all 6 parts passing).
- `log.md` — Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Redacted solution trajectory.
- `SHA256SUMS` — SHA-256 checksums of all committed files.

## Reproducing the Verification

```bash
python3 verify_all.py
```

All symbolic identities over $\mathbb{Z}$ and $\mathbb{Z}[1/2]$, exact mod-$n$ checks for odd $n \in \{3, 5, 7, 9, 15, 21\}$ and even controls $n \in \{2, 4, 6\}$, exact 3-shear stabilization verification, and microscopic finite-torus GSD cross-checks for $\mathbb{Z}_3$ and $\mathbb{Z}_5$ pass in ~15 seconds.
