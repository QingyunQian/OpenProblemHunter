# Verification notes

* On labels $(i,j)$ the sum has coefficient $\sqrt{p_i p_j}-\sqrt{p_j p_i}=0$. A pair of rows has exactly two shared columns, the state and their pair column. This is why the diagonal interference term has coefficient $2\sqrt{p_i p_j}$.
* With $p_i=p_j=p$, the label expectation difference is exactly $2-4p$ regardless of the input. For smaller or unequal weights the inequality uses the larger of the two weights.
* The allowed operator list has constant size at fixed $p,\epsilon$. The net must cover arbitrary continuous one- and two-qubit gates including their placement. A finite universal alphabet alone would not suffice for this question.
* At equality the exact reflection reaches, rather than exceeds, the interference target. The exact definition uses a non-strict inequality. The approximate dynamical comparison therefore assumes strict separation.
* With $M,\Lambda=O(N)$ and $B=N^b$, the exponent of the onset lower bound is $(b-1)2a/(2a+1)-1$. For $b>z+2$ this exceeds $z$ for sufficiently large fixed $a$.
