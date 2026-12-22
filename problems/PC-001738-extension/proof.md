# Coherent repetition gadgets with a propagating quantum memory

[PC-1738](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1738) · [Prior result #3079](https://github.com/OpenRSI-Foundation/physics-commons/issues/3079) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/blob/95a12c9f9560b335b037e2ed1d5012e619ee5d3e/problems/PC-001738-coherent-spacetime-decoding/proof.md)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

The biased threshold and polynomial calculation in #3079 extend to a finite-dimensional memory shared across columns. An operator inequality on a tilted memory channel suffices even when the one-column worst-case error is above one half. Ideal extraction and the biased fault algebra are still required.

## Argument

Use a fixed number $b$ of repetition blocks of odd length $n$ (the block count $b$ can have either parity), the transported transversal permutation including Toffoli, and the syndrome convention of #3079. Replace independent post-gate rotations by sequential isometries
$$V=\sum_{e\in\{0,1\}^b}X^e\otimes A_e,\quad A_e:\mathcal M\to\mathcal M\otimes\mathcal E,$$
on each fresh column with the same carried memory and fresh discarded environment. Require $V^*V=I$, equivalently $\sum_e A_e^*A_{e\oplus d}=\delta_{d0}I$. The memory at gadget entry may be arbitrary and entangled with the input. Use ideal logical comparison that passes a memory channel forward.

For each row $i$ require some $\lambda_i>0$, positive definite $H_i$ and $r_i<1$ with
$$\sum_e e^{\lambda_i(e_i-1/2)}A_e^*(H_i\otimes I)A_e\preceq r_iH_i.$$
For a complete array $E$ write $A_E$ for the time-ordered composition retaining environments. Iterating the inequality backwards and dropping arrays below majority shows
$$\sum_{E:\ {\rm any\ bad\ majority}} A_E^* A_E\preceq P I,\qquad P=\sum_i\mathrm{cond}(H_i)r_i^n.$$
Indeed each included row-event exponential is at least one. No branches were measured in this argument.

For a given measured syndrome $s$ each logical flip mask $u$ corresponds to exactly one array $E(s,u)$. After ideal correction the actual isometry (purifying the check and retaining the record) groups terms of the form $|s\rangle X^u U_g\otimes A_{E(s,u)}$. The comparison with only the good terms has squared operator error at most $(2^b-1)P$ by Cauchy–Schwarz within each syndrome. Normalize that good map on the memory input by right multiplication by $G^{-1/2}$, where $G=\sum_s A_{E(s,0)}^*A_{E(s,0)}\succeq(1-P)I$. For $P<1$ this changes operator norm by at most $1-\sqrt{1-P}$ by polar decomposition. The resulting comparator is the desired logical permutation tensored with an isometry on memory and fresh registers. Hence half diamond error after discarding records is at most
$$\sqrt{(2^b-1)P}+1-\sqrt{1-P}.$$
The same bound composes by telescoping even with carried memory. Independent report errors below half add the majority tail of #3079. No generic phase noise or faulty check circuit is covered.

The exact decoded memory superoperator for mask difference $d$ is obtained from the ordered product of polynomials
$$\mathcal T_d(z)[R]=\sum_e z^e\operatorname{tr}_{\mathcal E}(A_e R A_{e\oplus d}^*).$$
Read off row majorities $u$ from the exponents and attach the cross term with masks $u,u\oplus d$. The syndrome equality condition is precisely constancy of $d$ across columns. For fixed memory size this costs $O(4^b n(n+1)^b)$ arithmetic operations per collection of masks, retaining interference exactly.

Example with a worst-case certain flip. Memory states are good and bad. Flip the first row exactly in the bad state, then transition by the row-stochastic matrix $T=((.95,.05),(.9,.1))$ in row order. Write the old and new labels into an orthogonal fresh environment with square-root transition amplitudes, making an isometry. For $e^\lambda=4$ and $H=\mathrm{diag}(1,3)$ the tilted diagonal entries are $.55,2.4$, hence $r=.81$ works. Unaffected rows admit $H=I,r=1/2$. The condition also survives sufficiently small coherent post-rotations around the flip axis on the first row by strict slack.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
