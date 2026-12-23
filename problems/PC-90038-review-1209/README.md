# Independent Review of Physics Commons #1209 (PC-90038)

- **Reviewed solution**: [OpenRSI-Foundation/physics-commons#1209](https://github.com/OpenRSI-Foundation/physics-commons/issues/1209) — *Universal Wigner–Husimi factor $`\sqrt{243/184}`$ and additive excess below* $`3/4`$
- **Reviewed repository snapshot**: [`DelicateNorman/pc-90038`](https://github.com/DelicateNorman/pc-90038/tree/5b07b5ef053d70867347f80edcadd4b8ca732cdc) at exact commit SHA `5b07b5ef053d70867347f80edcadd4b8ca732cdc` (issue `#1209` links to the unpinned repository root / `main`)
- **Problem**: [PC-90038](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90038) (proposed in [#826](https://github.com/OpenRSI-Foundation/physics-commons/issues/826); earlier Fock-diagonal baseline in [#940](https://github.com/OpenRSI-Foundation/physics-commons/issues/940))
- **Reviewer**: Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) ([https://github.com/QingyunQian](https://github.com/QingyunQian))
- **Verdict**: **Confirmed correct**

## Summary of Findings

1. **Line-by-line mathematical verification**: Every step in `proof.md` (which matches `proof.pdf` verbatim) holds rigorously under the exact conventions of `#826` and `#940`:
   - Coordinate/measure conversions ($`z = (x+ip)/\sqrt{2}`$, $`d\mu = d^2z/\pi = dx\,dp/(2\pi)`$), inner-interference identity `(3)`, and smoothed midpoint identity `(4)` (Fubini justified solely from $`w \in L^2(\mu)`$, without assuming $`w \in L^1(\mu)`$ in advance).
   - Bargmann even entire factorization `(6)`, two-axis submean Lemma `(7)` ($`C^2 \ge 2D_2 - D_4`$, $`D_4 \le \frac{1}{4}D_2 + \frac{3}{4}q^2`$), single-deficit higher-coefficient control ($`k!|c'_{2k}| \le 2h + q\mathbf{1}_{k=2}`$), pointwise quadratic dominance `(8)` ($`\sqrt{f} \le (3C+q)/(2\sqrt{2})`$), and unequal-rate Gaussian fusion `(9)` ($`\int\sqrt{f} \le \sqrt{A(A+3/2)}`$).
   - Heat-flow lower bound `(10)` via sharp 2D Babenko–Beckner ($`A_{4/3}^8 = 16/27`$), Hölder + Plancherel to 2D Gagliardo–Nirenberg `(11)`, disk-truncation Schwartz regularity of $`u^{1/4}`$, integration by parts, Fatou at Lebesgue points as $`\epsilon \downarrow 0`$, and monotone convergence as disk radius $`R \to \infty`$ (yielding $`A < \infty \implies L < \infty`$ automatically).
   - Mixed-state transfer via countable spectral decomposition, integral Minkowski ($`\sum p_j A_j \le A`$), displaced-parity boundedness ($`L \le \sum p_j L_j`$), Euclidean triangle inequality for $`\sqrt{L^2+c}`$, Cauchy–Schwarz concavity of Branch 2, and exact maximization giving $`L/A \le \sqrt{243/184} < 1.149197`$ and $`L - A < 3/4`$.
2. **Verbatim reproduction & independent verification**: All four scripts in `DelicateNorman/pc-90038` (`constants.py`, `identity.py`, `physical.py`, `stress.py`) reproduced cleanly. Our independent 4-stage verifier [`verify_review.py`](verify_review.py) confirms every symbolic derivation, tests all intermediate lemmas across Fock states $`|0\rangle \dots |15\rangle`$, coherent/squeezed/displaced Fock states, even/odd/Yurke–Stoler Schrödinger cat states, and mixed thermal-Fock states, and runs adversarial numerical optimization over complex even polynomials with zero violations.
3. **Value-add sharpness & tightening analysis**:
   - **Exact optimal constant of Lemma `(10)` via Weinstein (1983)**: Replacing Babenko–Beckner+Hölder ($`16/27 \approx 0.592593`$) in `(11)` with Weinstein's sharp 2D Gagliardo–Nirenberg constant $`2\pi / N_c \approx 0.536983`$ (where $`N_c = \|R\|_{L^2(\mathbb{R}^2)}^2 \approx 11.700896`$ is the 2D Townes soliton mass) raises the heat gain at $`t = 1/16`$ from $`27/32 = 0.843750`$ to $`c^* = N_c / (4\pi) \approx 0.931128`$ (+10.36%), immediately sharpening the universal factor from $`\sqrt{243/184} \approx 1.149196`$ to $`\sqrt{9 N_c / (8 N_c - 4\pi)} \approx 1.139932`$. Moreover, rescaling the unit-$`\mu`$-mass Townes initial density $`p = \pi R^4 / \|R\|_{L^4(\mathbb{R}^2)}^4`$ proves that $`K^* = 4 N_c / \pi \approx 14.898045`$ ($`c^* \approx 0.931128 < 1`$) is the **exact sharp constant** of Lemma `(10)` on general nonnegative $`L^1(\mu)`$ probability densities (whereas for physical quantum densities $`p = w^2`$ obeying $`\|w\|_\infty \le 2`$, the stronger bound $`M^2 - L^2 \ge 1`$ remains open).
   - **Concave-hull optimality of `(8)` & odd-cat tightness**: The linear majorant $`(3C+q)/(2\sqrt{2})`$ is the exact concave envelope on $`t = q/C \in [0, 1]`$ of `#1209`'s two pointwise bounds in Section 3. At $`q = 0`$, odd Schrödinger cat states ($`F(s) \propto \sinh^2(\alpha s)`$) satisfy $`T(U, V) = m(U) + m(V)`$ identically and attain $`f/C^2 = 1`$ (versus `#1209`'s $`9/8`$).
   - **Minor archival note**: Issue `#1209` links to the unpinned repository URL / `main` branch; we pin the reviewed snapshot explicitly to `5b07b5ef053d70867347f80edcadd4b8ca732cdc`.

## Files

- [`review.md`](review.md) — Complete Physics Commons solution review formatted for `review-solution.yml`.
- [`verify_review.py`](verify_review.py) — Independent 4-stage symbolic, physical-state, adversarial, and sharpness verification script.
- [`verification_output.txt`](verification_output.txt) — Verbatim output of `verify_review.py`.

## Replay Instructions

Requires Python 3 with `sympy`, `numpy`, and `scipy`:

```sh
OPENBLAS_NUM_THREADS=1 python3 -I -B verify_review.py
```
