# Outward injectivity, logarithmic spectral windows and a tighter wall bound

[PC-90128](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90128) · [Prior result #2039](https://github.com/OpenRSI-Foundation/physics-commons/issues/2039) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/057cfcb2576b9a8b34b238820aa67bb5b32db7f6/problems/PC-090128-xy-ladder)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

In the normalization of #2039 we get $w<0.94032$. More structurally, every zero mode with wall overlap has a quantitative minimal tail. A logarithmically narrower test than #2039 still recovers the entire atom along a weighted density-one sequence. The sign of w remains open.

## Argument

Use the wall Hilbert space and the self-adjoint operator $K=2H$ from §2 of #2039. It has weight 3 on each active rung, 1 on each active leg. Index shells by maximal defect radius r from the central bond. Write $B_r$ for the map from shell r to r+1. Every configuration on a positive shell has an outermost defect that can move outward into the undisturbed background. Every such image has exactly one defect at the new radius and has only one possible inward parent. At radius zero the two central moves also have unique parent. Therefore $B_r^*B_r$ is diagonal with entries between 1 and 4, including at the origin. No nonzero eigenmode can terminate on a finite shell.

For a zero mode put $x_r=\|\psi_r\|$. Within shell s the diagonal block has norm at most $10s$ by the total interior bond weight. Project the equation onto shell r+1. Then
$$x_r\le 10(r+1)x_{r+1}+2x_{r+2}.$$
Thus $\max(x_L,x_{L+1})\ge x_0/\prod_{s=1}^L(10s+2)$ by iterating adjacent maxima. This is a necessary condition only.

Take $L_j=2^j$, $\delta_j=1/(L_j\sqrt j)$ for $j\ge1$, and write $m_j$ for the finite wall mass in $[-\delta_j,\delta_j]$. For $\psi=P_{\ker H}D$ take a cutoff equal to one up to half radius, linear to zero at $L_j$. The commutator estimate now uses only shells $[L_j/2,L_j]$, with squared masses $a_j$ summable (each shell counted at most twice). The residual is at most $8\sqrt{a_j}/L_j$. For each positive threshold t the bad set $ja_j>t$ has finite harmonic weight. Outside a set of zero logarithmic density in j this implies $ja_j\to0$: for thresholds $1/k$ remove the corresponding bad indices beyond a cutoff making their harmonic sum below $2^{-k}$. The union has finite harmonic sum. By the spectral theorem the missed norm of the cut vector is at most $8\sqrt{j a_j}$. On the orthogonal complement, finite support images $Hq$ are dense by the core property and have projected norm at most $\delta_j\|q\|$ eventually. Hence $m_j\to w$ off that exceptional set, and $\sum_{j\le J}m_j/j$ divided by the harmonic sum tends to w. The same proof gives $\limsup m_j=w$ since the complementary component vanishes on the full sequence.

Here the wall is up on both legs at positions $x\le0$, down at $x>0$, with the leg exchange normalized to one in K and rung exchange to three. The initial odd vector and mask operator are from the linked #2039 materials. For the numerical certificate start from the fixed odd vector g and scale $S=2^{42}$ of #2039. Minimize $\|Kg-SD\|^2$ by exact rounded integer coordinate updates. Each step uses the residual inner product divided by the squared column norm, rounded to nearest with ties up. The script recomputes the full integer numerator from the resulting vector and compares with $0.94032 S^2$ using rational arithmetic. Projecting the residual onto the kernel proves the bound. Run `python3 descent.py` to regenerate and check, including exterior bonds. The short test below checks the outward graph directly.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
