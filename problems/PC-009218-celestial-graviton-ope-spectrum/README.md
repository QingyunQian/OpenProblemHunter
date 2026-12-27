# PC-009218 (PC-9218): Independent Operator Spectrum Behind the Celestial Graviton OPE

**Contributor:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Status:** Complete negative resolution (10 theorems, 11 independent symbolic and 24–39 digit numerical checks passing)

## Summary

This directory contains a complete negative resolution of Physics Commons problem **PC-009218** (`PC-9218`): determining whether tree-level celestial graviton correlators in four-dimensional Einstein gravity—in plain Mellin, shadow-transformed, light-transformed, leaf-amplitude, or off-shell regularized formulations—define a single closed, associative $SL(2,\mathbb{C})$ boundary operator algebra with one spectrum controlling the $s$-, $t$-, and $u$-channel conformal block decompositions at generic, non-soft kinematics.

We prove that **no such channel-independent boundary operator algebra exists**, identifying exact obstructions for both **(i) OPE closure and associativity** and **(ii) all-channel four-graviton block decomposition** across all five formulations:

1. **4D translation localization (Theorem 1):** $\det(q_1, q_2, q_3, q_4) = -4i\, z_{13} z_{24} \bar z_{13} \bar z_{24}(z - \bar z)$ forces every translation-invariant four-graviton correlator onto $z = \bar z$; in the $12\rightleftharpoons 34$ channel the Mellin correlator vanishes identically on the entire $s$-channel disk $|z| < 1$, contradicting the nonzero $3^+ 4^+$ collinear OPE.
2. **Mixed-helicity $1/s_{123}$ associativity obstruction (Theorem 2):** Unlike the self-dual $+++\to +$ sector, the mixed-helicity three-collinear splitting $1^+ 2^+ 3^- \to P^+$ retains an irreducible $1/s_{123}$ pole (residue $= M_4^{\mathrm{MHV}} \neq 0$), violating the meromorphic double-residue identity on $\mathbb{CP}^1$ and producing a Gauss hypergeometric branch cut on $\bar\eta \in (-\infty, 0)$.
3. **Single-minus vs. MHV non-closure (Theorem 3):** Matching the vanishing tree-level single-minus correlator $\langle G^- G^+ G^+ G^+ \rangle = 0$ is algebraically inconsistent with a non-contact three-point correlator $\langle G^- G^+ G^+ \rangle$ required by the MHV $12$-OPE.
4. **Shadow-basis real-axis pinch singularity & cross-channel breakdown (Theorems 4–6):** For generic non-soft $\Delta_1 \notin \{0,1\}\cup\mathbb{Z}_{\ge 4}$, every nonzero combination $c_s J_s + c_t J_t + c_u J_u$ exhibits a codimension-1 singularity $|\operatorname{Im} x|^{2\Delta_1-3}$ with exact nonzero amplitude $\mathcal{C}_{\mathrm{pinch}}(\Delta_1)$ inside at least two of the three OPE convergence disks $D_s, D_t, D_u$ (vanishing accidentally at Surubaru–Zhu's soft point $\Delta_1 = 0$). Even inside the compatible $s$-channel disk, the exchanged spectrum $\Delta = \tilde\Delta_1 + \Delta_2 + M$ is strictly disjoint from both the collinear graviton $G^+_{\Delta_3+\Delta_4}$ and its shadow $\widetilde{G}^-_{2-\Delta_3-\Delta_4}$, while Olsson $t$- and $u$-channel continuations are dominated by non-factorizable $(x,\bar x)$-mixing $F_1$ and $G_2$ terms (99.88% error under monodromy projection).
5. **Single-valued completion, light transforms, leaf amplitudes, and shadow-completed OPEs (Theorems 7–10):** Restoring single-valuedness at $\Delta_1 = 0$ breaks 4D translation invariance and forces a spurious spin-$J=-1$ pole with nonzero leading soft residue $(2+i\lambda_2)/\pi$ (violating Weinberg's soft theorem); double-light-transformed four-graviton correlators exhibit an exact codimension-1 diagonal branch cut $|\bar z - z|^{\Delta_1+\Delta_2+1}$; off-shell four-graviton leaf amplitudes are non-unique across Hodges, KLT, and Mandelstam-symmetric forms and no single rational prefactor times a spin-0 $\mathbb{H}_3$ contact diagram can reproduce both $G^-$ and $G^+$ $t$-channel poles; and any finite sum of $s$-channel shadow-completed graviton partial waves $\Psi_{\Delta,J}$ has strictly spin-0 leading $t$-channel asymptotics $C_0 + C_1 |1-z|^{2(\Delta_1+\Delta_4-1)}$ with zero $t$-channel graviton poles.

## Files

- [`proof.md`](proof.md): Complete self-contained mathematical proof (Theorems 1–10).
- [`verify_all.py`](verify_all.py): Independent symbolic (`sympy`) and 38-digit numerical (`mpmath`) verification suite covering all 11 checks.
- [`verification_output.txt`](verification_output.txt): Complete captured output of `python3 verify_all.py`.
- [`log.md`](log.md): Concise research and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl): Redacted session trajectory.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 integrity manifest for all tracked files.

## Reproducing the Verification

```bash
python3 verify_all.py
```

Requires Python 3 with `sympy` and `mpmath`. All 11 checks pass with exit status 0.
