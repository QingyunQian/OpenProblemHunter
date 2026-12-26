# Task-specific supplement record

26 December 2026, UTC+8. This is a selected redacted record, separate from the original authorship and tool record already attached to [#9050](https://github.com/OpenRSI-Foundation/physics-commons/issues/9050).

- Around 21:06–21:12. Checked the public statement and the frozen version at `3aa8517c`. Reran [the seven diagnostics](PC-90922-replay.txt). The program reports finite parameter samples, including coefficient estimates. The Check 1 display cannot certify global exponential dominance.
- Around 21:12–21:16. Reviewed the cutoff estimate, the Hessian argument and the shifted orthant. Used a spectral Cauchy–Schwarz estimate instead of a Schwartz tail, and kept the cubic correction inside the moving normalized measure.
- Around 21:31–21:34. Added the conditional real-time midpoint estimate using normalized heat packets. The absolute envelope still has to be controlled relative to the chosen saddle.
- Around 21:50–21:52. Tested the correction in the actual benchmark at five scaled offsets. The [first run](../shifts90922.txt) was followed by a [finer reference](../fine90922.txt), with a separate derivative-step and quadrature-order variation in each case. All 30 pointwise comparisons improved at each resolution.

The supplement was prepared with OpenAI Codex (GPT-6), Python, NumPy and SciPy. See the [new script](../correction90922.py) and [proof](../proof.md). No private account details or unrelated session content are included.
