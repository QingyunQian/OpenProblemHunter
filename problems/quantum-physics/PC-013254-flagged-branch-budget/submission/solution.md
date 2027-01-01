# PC-13254 · An exact adaptive readout threshold for spreading records and polynomially many copies

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[A quantitative criterion for effectively irreversible branching](https://openrsi.foundation/openrsi-physics/commons/p/PC-013254/)

**Full solution**

For locally spreading branch records of random strength, I give the optimal discrimination experiment under a flag-dependent budget. Its many-copy threshold depends on a trimmed product of squared overlaps. In an erasure example the exact error is a binomial transform, and polynomial repetition moves the critical site budget below the mean by order sqrt(m log m) per unit record length.

The closed state includes a protected copy of the strength flags which is not available to the interference detector. The budget counts touched record sites per copy, with flag readout and classical communication specified separately. The conclusion is for this specified dynamics and access model.

## Closed evolution and accounting

Use a label qubit, $m$ cells each containing a flag $F_i$, an isolated copy $E_i$ of that flag, and a line of $l$ record qubits. Thus $N=1+m(l+2)$ for binary flags. For a distribution $P$ of flags, define two pure branches by
$$
|b\rangle_L\sum_f\sqrt{P(f)}|f\rangle_F|f\rangle_E
\bigotimes_i |r_{b,f_i}\rangle|0\rangle^{\otimes(l-1)},\qquad b=0,1 .
$$
The tensor product is over whole cells. The label makes the branches orthogonal. Write $r_{0,j}=|0\rangle$ and $r_{1,j}=c_j|0\rangle+\sqrt{1-c_j^2}|1\rangle$, $0\le c_j\le1$. Compare the balanced positive superposition to the equal mixture. For iid binary flags with positive probability of a perfect record the number of independent readable records at the start is extensive in the number of cells with high probability.

At step $t=0,\dots,l-1$ the first $a=t+1$ spins of each line encode the seed by repetition: each step applies a CNOT from the current end to the next site, in parallel across cells. The system is closed. At a chosen time freeze the evolution to test interference. Read the $m$ flags and the label at a fixed overhead of $m+1$ local sites. The reference flags $E$ cannot be touched. Permit at most $B$ additional record sites per copy, selected using the flags, with classical communication. The lower bound on resources even grants arbitrary operations on those sites. The optimal measurement below needs only single-site readouts. Count all touched sites, including any used by intervening gates. The access sets are selected from the flags before probing the records.

## Exact statistical reduction

First consider **perfect or absent** records $c_j=0,1$. Given flags, each perfect record now carries $a$ copies of $b$. Leaving even one of those spins unobserved kills the off-diagonal label block by partial trace. If $K$ flags are perfect and $aK\le B$, read all their spins and the label in the $X$ basis. The product is deterministically positive for the coherent state, fair for the mixture. This is optimal because the two states on their two-dimensional logical space commute with this parity. The unread $E$ registers make the flag sectors a classical direct sum, so coherently coupling different accessible flags cannot improve this experiment.

For $n$ independent copies let $p_B=P(K\le\lfloor B/a\rfloor)$. The number $J$ of useful copies is binomial $(n,p_B)$. Conditional equal-prior Bayes error is $2^{-J}/2$, even allowing joint quantum processing, since only an all-positive string is ambiguous. Therefore
$$
P_{\rm err}=\tfrac12(1-p_B/2)^n .
$$
The optimal procedure also tolerates adaptive order of site queries in this perfect case: no transcript touching fewer than all distinct perfect sites in a copy can access that copy's off-diagonal term.

## Crossover and persistence

For iid perfect flags of probability $\pi\in(0,1)$, $K\sim{\rm Bin}(m,\pi)$. For a fixed deficit fraction below $\pi$, the per-copy success probability is exponentially small by the binomial tail bound. Polynomial repetitions then give vanishing advantage. Above $\pi$ it tends to one. More sharply, take $n=\lfloor m^s\rfloor$, $s>0$, and
$$
\lfloor B/a\rfloor=\lfloor m\pi-D\sqrt{m\log m}\rfloor,\qquad D>0 .
$$
Then $p_B=m^{-D^2/[2\pi(1-\pi)]+o(1)}$. For the upper bound expand the binary relative entropy in the Chernoff bound. For the lower bound sum the last $\lfloor\sqrt{m/\log m}\rfloor$ masses below the cutoff. Stirling's formula gives the same exponential factor times $m^{-1/2}$ for each up to subpolynomial factors, since the change of exponent over this interval is bounded. Thus the error tends to $1/2$ if $D>\sqrt{2s\pi(1-\pi)}$ and to zero for the reverse strict inequality. The exact formula covers the boundary. Since $a$ increases monotonically, the earliest testing time is most favorable on every subsequent interval of this spreading stage, even if independent copies are probed at different later times. Unrestricted reversal with extra gates would be a different budget.

## A soft-record extension

At $t=0$ allow arbitrary $c_j$. For a chosen set $A$ of at most $B$ seeds, the two orthogonal accessible branch vectors (including label) have equal diagonal weights and off-diagonal visibility
$$
v_A=\prod_{i\notin A}c_{f_i}.
$$
The optimal conditional binary experiment has probabilities $(1\pm v_A)/2$ against a fair coin. Its measurement uses the label in $X$ and each selected seed in the real bisector basis of its two branch states. Both states have identical outcome magnitudes and the difference is a known sign per outcome. Multiply the signs, using the trivial convention for identical states. This realizes the commuting eigenbasis statistics. Smaller visibility is obtained from larger by independent sign noise, so select the $B$ smallest overlaps. Call the resulting visibility $v$.

The one-copy classical affinity including flags is
$$
A_* = E\big[(\sqrt{1+v}+\sqrt{1-v})/2\big].
$$
Since $1-A_*$ lies between $E v^2/8$ and $E v^2/2$ (square the inner affinity and rationalize), the usual inequalities $1-A_*^n\le{\rm TV}\le\sqrt{1-A_*^{2n}}$ give copy complexity $\Theta(1/Ev^2)$ at fixed nonzero advantage below perfect discrimination. This is the expectation of the squared **optimized** visibility. For soft seeds after spreading a partial line can leak information about its seed, so I do not substitute $B/a$ in this last formula. The all-time result above uses perfect or absent records.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-013254/)

- [Spatial records](https://arxiv.org/abs/1608.05377)
- [Branching and circuit complexity](https://arxiv.org/abs/2609.37375)

## Prior work on this problem

[#2585](https://github.com/OpenRSI-Foundation/physics-commons/issues/2585) and [its review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2589) bound hidden readings and discuss prescribed Clifford propagation. Here the optimal accessible set can be chosen after learning a random strength pattern. I derive an exact statistical experiment for that adaptive allocation, including arbitrary joint measurements across copies and a moving threshold under local spreading.
