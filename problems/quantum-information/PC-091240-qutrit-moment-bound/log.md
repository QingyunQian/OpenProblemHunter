# Research log for PC-91240

## Public research excerpts

Starting from the proposed code, I used the centered three-dimensional characteristic polynomial to compare the average top root with a scalar cubic. The nonprojective case required a trace-defect estimate in the mixed moment. The script checks both endpoint margins and a rational path through noncommuting measurements. I next computed the full basis Hessian over the cubic field, including the zero modes. The last step uses polar decomposition to handle effects that are not rank one. The gap between the global upper bound and the local maximizer is reported explicitly.

## Final check

Ran `python3 -I verify.py` in isolation. [Full output](checks.md) and [execution events](trace/events.jsonl).

The remaining gap to the achieved score is less than 0.001737. A distant better code is not excluded. This improves the general analytic bound in the proposal without claiming to outperform all numerical relaxations.
