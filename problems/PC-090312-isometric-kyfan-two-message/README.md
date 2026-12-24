# PC-090312: Two-Message LOCC Discrimination of Three Maximally Entangled States for All $d \ge 75$

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))  
**Problem:** [PC-90312](https://openrsi-foundation.github.io/openrsi-physics/#commons/p/PC-90312) ([#2889](https://github.com/OpenRSI-Foundation/physics-commons/issues/2889))  
**Builds on:** [#5192](https://github.com/OpenRSI-Foundation/physics-commons/issues/5192) ($`d \ge 88`$), [#3997](https://github.com/OpenRSI-Foundation/physics-commons/issues/3997) ($`d \ge 104`$), and [#3127](https://github.com/OpenRSI-Foundation/physics-commons/issues/3127) ($`d \ge 140`$).

## Summary of Results

We prove that every triple of mutually orthogonal maximally entangled pure states in $\mathbb{C}^d \otimes \mathbb{C}^d$ admits an exact one-copy two-message ($`A \to B \to A`$) LOCC discrimination protocol (with at most $d^2$ scaled partial-isometry Alice Kraus operators of rank at most $`r`$) whenever:

| Relative Hermitian span $m$ | Rank $r$ | #3127 | #3997 | #5192 | **This work** | Improvement vs. #5192 |
|---|---:|---:|---:|---:|---:|---:|
| **All triples ($`m \le 6`$)** | 4 | 140 | 104 | 88 | **$`d \ge 75`$** | **$`-13`$** |
| **$`m \le 5`$** | 4 | 135 | 100 | 86 | **$`d \ge 73`$** | **$`-13`$** |
| **$`m \le 4`$** | 3 | 74 | 54 | 46 | **$`d \ge 44`$** | **$`-2`$** |
| **$`m \le 3`$** | 3 | 70 | 50 | 44 | **$`d \ge 42`$** | **$`-2`$** |

The remaining intermediate finite gap $5 \le d \le 74$ (and two-message tightness at $`d = 4`$) remains open.

## Key New Techniques

1. **Grassmannian Balanced-Isometry Existence (Lemma 1):** Elementary second-variation proof on $`\mathrm{Gr}(r, d)`$ guaranteeing an exact isometry $`X_0 \in \mathrm{St}(d, r)`$ satisfying all $`p < 2r`$ traceless constraints whenever $`d \ge r(1 + \lfloor p/2 \rfloor)`$.
2. **Anisotropic Penalized Frame Energy $`\Phi_{\alpha, l}`$ and Isometric Limit ($`\alpha \to \infty`$):** Uniformly bounds $`\Phi_{\alpha, l}(X_{\alpha, l}) \le 2r < \alpha`$, automatically forcing full rank $r$ and driving $`X_\alpha^* X_\alpha \to I_r`$ so the limiting Gram matrix has exact scalar diagonal blocks $`I_r`$.
3. **Ky Fan Spectral-Gap Elimination (Lemma 2):** Evaluates the second-variation trace on the bottom-$`k`$ eigenbundle $`\mathcal{V}_k`$ for $k \in \{1, r-1, r\}$ to cancel $`e_{1,\alpha}`$ and $`e_{r-1,\alpha}`$ identically at finite $\alpha$ before passing to $\alpha \to \infty$, yielding $`d c^2 \le 2r^2 + \frac{p(d-r)}{2(d-r)-p}(1 + M_{\mathrm{off}}(Z))`$.
4. **Joint $`(Y, Y_0)`$ Separation Coupling & Golden Weighted AM–GM Bound (Lemmas 3–5):** Couples the separating witness $`Y \in \mathcal{K}_{\mathrm{pair}}(r)^*`$ directly to the replacement operator $`Y_0 = \frac{1}{3} G_y \otimes v v^*`$ using the exact weights $`w_i = (4 - 3t_i)/(6t_i + 1)`$ ($`w_i t_i = \frac{1}{3} - \frac{(3t_i-1)^2}{3(6t_i+1)} \le \frac{1}{3}`$) and Weyl's inequality, collapsing each cutoff to a 2-variable bound certified by outward-rounded interval arithmetic (`mpmath.iv`, 30-digit precision).

## Files

- `proof.md`: Complete, self-contained proof of Theorem 1 and Lemmas 1–5.
- `verify.py`: Six-pillar independent verification suite (interval-arithmetic certification, Lemma 1 balanced-isometry construction, $`\Phi_{\alpha, l}`$ / Ky Fan identity checks on real unitary triples, 5,000-trial adversarial dual-cone check, end-to-end two-message LOCC POVM assembly on concrete $d = 8$ and $d = 6$ triples with 3 negative controls, and PC-90312 reference benchmarks).
- `verification_output.txt`: Exact captured output of `python3 verify.py`.
- `trace/log.md`: Concise derivation and verification work log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted AI reasoning and tool-use trajectory.
- `SHA256SUMS`: SHA-256 integrity manifest for all tracked files.

## Running Verification

```bash
python3 verify.py
sha256sum -c SHA256SUMS
```

Requires Python 3.10+ with `numpy`, `scipy`, and `mpmath`. Do not pass `-O` to `python3`, as assertions are part of the verification suite.

## Revised certificate

Run `python3 verify.py` with assertions enabled and NumPy, SciPy, mpmath and SymPy installed. Pillar 1 differentiates the rational function symbolically and rejects the old split by exact arithmetic. At s = 3/20 the minimum numerator on the inner domain is 51/200. The complement uses z ≥ 600/319. Intermediate interval endpoints stay in interval precision and final binary upper bounds are enlarged toward positive infinity. Pillar 4 checks the individual weight product as well as the combined inequality. The four dimension cutoffs are unchanged.

Revision work used OpenAI Codex and a remote CPU. The original trace is preserved.
