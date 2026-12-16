# PC-006238: Obstructions to Universal Tree-Level Double-Copy Constructibility of Flat-Vacuum Supergravities

- **Problem ID:** `PC-006238` (*Double-copy constructibility of supergravity tree amplitudes about flat vacua*)
- **Result:** **Disproof (Counterexample & Exact Obstruction Theorems).**
- **Author:** Qingyun Qian ([https://github.com/QingyunQian](https://github.com/QingyunQian))

## Summary

We refute the conjecture that every local, unitary, two-derivative supergravity admitting a flat Minkowski vacuum can be realized as a tree-level amplitude double copy of two local gauge theories under a pole-consistent tensor-product projection:

1. **Explicit Counterexamples (`V === 0`, unitary, local, two-derivative):**
   - **Model 1A** ($\mathcal{N}=1$ SUGRA + 1 Abelian vector + 1 chiral multiplet, $K=\Phi\bar\Phi$, $W=0$, $f(\Phi)=1+\sum_{k=2}^M \frac{c_{k+2}}{k!}\kappa^k\Phi^k$ with $c_4\neq 0$).
   - **Model 1B** ($\mathcal{N}=2$ ungauged SUGRA + $n_V=1$ vector multiplet with non-homogeneous prepotential $F(X)=-\frac{i}{2}((X^0)^2-(X^1)^2)+\sum_{k=4}^{M+2}\frac{c_k}{k!}\kappa^{k-2}(X^1)^k/(X^0)^{k-2}$).
   - **Model 2** ($\mathcal{N}=1$ pure chiral SUGRA with $W=0$ and $K=\Phi\bar\Phi+\sum_{k=2}^M \frac{a_k}{(k!)^2}\kappa^{2k-2}(\Phi\bar\Phi)^k$).
2. **Exact Contact-Propagator & Special-Kähler Cancellation:** Certifies $\langle F^+_{ab}(P)F^+_{cd}(-P)\rangle = -\frac{1}{4}(g_{ac}g_{bd}-g_{ad}g_{bc}+i\epsilon_{abcd})$ across all 256 Lorentz components, explaining $C-\frac{1}{2}A^2=0$ at $c_k=0$ versus $D-\frac{1}{2}B^2=\operatorname{diag}(0,-\frac{i}{2}c_4)\neq 0$ for $c_4\neq 0$.
3. **Class-I & Class-II Obstruction Theorems:** Exhausts all 225 4-point helicity splits in both two-derivative gauge theories (including spontaneous Higgsing via $(T^1\varphi_{\mathrm{phys}})^\dagger(T^b v)\equiv 0$ and massive states) and all-orders BCJ higher-derivative theories, plus an unbounded functional moduli count defeating finite-content double copies.

## Directory Contents

- [`proof.md`](proof.md) — Complete mathematical refutation and obstruction proofs.
- [`verify_all.py`](verify_all.py) — Standalone pure-Python-3-stdlib 6-stage exact verifier.
- [`verification_output.txt`](verification_output.txt) — Verbatim output of `python3 -IS verify_all.py` (`6/6 STAGES PASSED`).
- [`log.md`](log.md) — Chronological research and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Redacted and audited problem-solving trajectory.

## Reproduction

```bash
python3 -IS verify_all.py
```

Runs with Python 3.12+ standard library only (verified on a Linux x86_64 compute node in ~6 seconds, 0 failures).
