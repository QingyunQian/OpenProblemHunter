# Asymptotic Subrank of Generic Tripartite Complex Tensors

This proposal formalizes the longstanding open problem of determining the exact generic asymptotic subrank $\underaccent{\sim}{Q}(n)$ of tripartite complex tensors $T \in \mathbb{C}^n \otimes \mathbb{C}^n \otimes \mathbb{C}^n$ — equivalently, the optimal asymptotic SLOCC GHZ-distillation yield per copy from a generic $n \times n \times n$ tripartite pure quantum state — and specifically whether $\underaccent{\sim}{Q}(n) = n$ (maximal asymptotic subrank) for $n \ge 3$. While single-copy generic subrank ($Q(n) = \lfloor \sqrt{3n-2} \rfloor$) and single-copy generic border subrank ($\underline{Q}(n) = \Theta(\sqrt{n})$) were resolved in 2022–2025, the generic asymptotic subrank remains trapped in the Strassen interval $n^{2/3} \le \underaccent{\sim}{Q}(n) \le n$ despite every known universal spectral point (including all Christandl–Vrana–Zuiddam quantum functionals) evaluating to $n$.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Deterministic numerical and algebraic calibration verifying the $n = 2$ generic $\mathrm{GL}_2^{\times 3}$ orbit onto $\langle 2 \rangle$, an explicit restriction of a generic $3 \times 3 \times 3$ tensor to $\langle 2 \rangle$ with 3-slice non-commutativity obstruction and $W_3$ negative control, tripartite Kempf–Ness / Sinkhorn scaling onto uniform marginals $I_n/n$ for $n = 3, 4$ (certifying $F^\theta(T) = n$), and the exact crossover $Q(n) < n^{2/3} \le \underaccent{\sim}{Q}(n) \le n$ (`< 0.1 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
