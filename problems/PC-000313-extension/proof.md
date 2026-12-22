# Haar dephasing without small records in a single low-entropy macrospace

[PC-313](https://openrsi.foundation/openrsi-physics/#commons/p/PC-313) · [Prior result #3255](https://github.com/OpenRSI-Foundation/physics-commons/issues/3255) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/0b2120dd0338cae4b1a8880841bc308e679632aa/problems/PC-000313-bell-records)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

This addresses both limitations in #3255. The macroprojector is identical in all cases, and the pointer interacts on the whole space. A typical state decoheres without accessible small records, a product state forms extensive records and a correlated state avoids dephasing. All three have identical coarse histories. This is an exact spin model with a central spin, not a cosmological typicality claim.

## Argument

Take $N$ even, pointer $S$, labels $B_j$ and clocks $C_j$, all qubits. Put
$$H=\sum_{j=1}^N Z_{B_j}(Z_{C_j}+Z_S).$$
All terms are real, commuting and two-body, with time reversal given by complex conjugation. Coarse grain by the count of clocks with $X=-1$, with the pointer prepared in $|+x\rangle$ and otherwise left unread. The initial pure-state space has the pointer and all clocks in $|+x\rangle$ with arbitrary label vector $\psi$. It has dimension $2^N$ in dimension $2^{2N+1}$. Equivalently one fixes the initial pointer separately from the bath macroprojector. The bath macrospace rank at count $k$ is $2^N\binom Nk$.

**Common history.** For each label string $z\in\{\pm1\}^N$ the clocks rotate independently, with minus probability $\sin^2 t$ regardless of sign. Thus the count is binomial for every $\psi$. Even joint sequences of count projectors have identical probabilities, since sign changes conjugate the clock dynamics by products of clock $X$ operators fixing the input and all count projectors. Label sectors are orthogonal. At $t_*=\pi/4$ the bath Boltzmann entropy increases by $N\log 2-o(N)$ with probability tending to one by binomial concentration and Stirling.

The pointer coherence relative to its initial value is
$$c(t)=\langle\psi|\exp(-2it\sum_j Z_{B_j})|\psi\rangle.$$
For a subset of cells $A$, conditional on the two pointer $Z$ values, branch states have trace distance (half trace norm) equal to that between $\rho_A=\operatorname{tr}_{A^c}|\psi\rangle\langle\psi|$ conjugated by the two opposite label rotations on $A$. The clock couplings act by the same cellwise isometry on both branches. This formula includes access to **both** qubits of every collected cell.

* For product labels $|+x\rangle^{\otimes N}$, $c=(\cos 2t)^N$ and each cell has distance $|\sin2t|$. There are $N$ perfect records at $t_*$ and $N$ high-quality records throughout a fixed small neighborhood.
* For labels supported on zero magnetization, $c=1$ always. One can use a superposition of two complementary balanced strings. The spin coupling is present in the Hamiltonian, but this state is in its kernel.
* For Haar labels, $\mathbb E c=(\cos2t)^N$ and $\mathbb E|c-\mathbb E c|^2\le1/(2^N+1)$ by the two-copy Haar identity $(I+\mathrm{Swap})/[2^N(2^N+1)]$. On $[\pi/8,3\pi/8]$ the mean has modulus at most $2^{-N/2}$. A mesh of spacing $N^{-3}$, Chebyshev and the derivative bound $2N$ give uniform $o(1)$ coherence with high probability. Yet every fragment of size at most $N/16$ has $o(1)$ distance **at every time** with high probability. Indeed for $a=2^{|A|}, b=2^N/a$ the same identity gives $\mathbb E\operatorname{tr}\rho_A^2=(a+b)/(ab+1)$. The squared distance between branches is at most $\|\rho_A-I/a\|_1^2$, of expectation at most $a/b$. A union bound at distance $2^{-N/8}$ costs at most $(N+1)2^{N[H_2(1/16)-7/8+1/4]}=o(1)$, with binary entropy in bits. This also covers fragments made of fewer individual qubits.

Thus Haar typicality on the *same* initial macrospace predicts suppression of interference but excludes redundant small records here. Record formation is sensitive to the correlations discarded by that coarse graining. The model permits recurrences and has an extensive-degree pointer. It says nothing universal about geometric short-range Hamiltonians or a specified physical Past Hypothesis.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
