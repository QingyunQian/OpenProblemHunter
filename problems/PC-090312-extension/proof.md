# A skew compression cuts the two-message dimension threshold to 88

[PC-90312](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90312) · [Prior result #3997](https://github.com/OpenRSI-Foundation/physics-commons/issues/3997) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/eacf3a4334fd48b92828f31c3fde3a8aa27752a0/problems/PC-090312-stationary-gram)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

Every orthogonal maximally entangled triple admits a perfect two-message, one-copy protocol for d at least 88, down from 104 in #3997. The sufficient cutoffs at relative Hermitian span at most 5, 4 and 3 become 86, 46 and 44. This is a range improvement, with smaller dimensions unresolved here.

## Argument

We use the Gram cone and protocol of [Zhang and Cui, #3127](https://github.com/DelicateNorman/pc-90312/blob/ace718c4dce029eb9374d480180f227e47a00094/submission/proof.md), especially Lemma 1 and §4. The new step is to take the quadratic-form bound only on rank-one **tangent** replacements for missing directions. The cross term then has a sign.

For the three trace-orthogonal unitaries let $B_j$ be a basis of the real span of both Hermitian parts of each $U_i^*U_k$ for $i<k$ and one arbitrary traceless Hermitian separator. Write $p$ for its dimension and choose $r=3,4$ with $p<2r$. For $X$ of size $d\times r$ put $W_X=[U_1X,U_2X,U_3X]$, $Z_X=W_X^*W_X$, $P_X=W_XW_X^*$ and $\ell_j=\operatorname{tr}B_jXX^*$. Minimize
$$\|Z_X-I\|_F^2/3+l\sum_j\ell_j^2$$
for positive integers $l$ tending to infinity. Coercivity gives a minimizer. As in #3997, variation under scaling makes the value $s=r-t$ with $t=\|X\|_F^2$. The first variation gives $MX=0$ for
$$M=-I+\tfrac13\sum_iU_i^*P_XU_i+l\sum_j\ell_j B_j,\qquad\operatorname{tr}M=3t-d.$$
Dividing the second derivative by four on $\mathcal T=\{D:\Re\operatorname{tr}D^*B_jX=0\ \forall j\}$ gives
$$Q(D)=\operatorname{tr}MDD^*+q(D)\ge0,\qquad q(D)=\|W_XW_D^*+W_DW_X^*\|_F^2/6.$$
For $d>3r$, $X$ has rank $r$. Otherwise for unit $v\in\ker X$ every $D=yv^*$ is tangent with $q(D)=0$, contradicting the negative trace of $M$.

Extend this formula for $Q$ to all directions. Its real trace is $6rt-2ds$. Indeed, pairing each matrix unit with its imaginary multiple kills the square cross term and trace orthogonality gives $2dt$ for the trace of $q$. On the subspace of directions with columns in $\mathrm{ran}(X)$ the $M$ term vanishes. With $P$ the range projector, the same pairing restricted to this subspace gives
$$\tfrac23\sum_{i,k}\operatorname{tr}(X^*U_i^*U_k X)\operatorname{tr}(PU_k^*U_i)=2rt+o(1).$$
The off-diagonal first factors vanish in the limit by the penalties and the second factors are bounded.

**Missing trace.** In the orthogonal complement of that range subspace, intersecting with $\mathcal T$ loses at most $p$ real directions. For any unit lost direction $N$, spectrally decompose $NN^*$ into a convex mixture of $yy^*$, where $y$ is unit and $y\perp\mathrm{ran}(X)$. Choose a unit $v$ with $D=yv^*\in\mathcal T$, possible by $p<2r$ real linear equations. Set $C_{ik}=y^*U_i^*U_kXv$. Its diagonal vanishes. Testing the two Hermitian parts gives $C_{ik}+\overline{C_{ki}}=0$, so $C^*=-C$. Since $W_XW_D^*=\sum_i U_i Xv y^*U_i^*$, expansion gives the exact identity
$$q(D)=\tfrac13\big(\operatorname{tr} Z_X Z_D+\Re\operatorname{tr} C^2\big)
=\langle Z_X,Z_D/3\rangle-\|C\|_F^2/3.$$
This removes a factor two even when $C=0$.

Take a convergent subsequence and use $s,t,Z$ for the limits. The diagonal blocks of $Z$ agree, off-diagonal blocks are traceless, and $\|Z-(t/r)I\|_F^2\le3s(1-s/r)$. For every unit $D$, $Y=Z_D/3$ is positive of trace one. Lemma 1 of #3127 bounds the squared norm of its projection onto the balanced linear space by $a=1-2/(3r)$. Removing the scalar part and using Cauchy–Schwarz gives
$$\langle Z,Y\rangle\le L(s)=1-s/r+\sqrt{3s(1-s/r)(a-1/(3r))}.$$
The finite-$l$ error is uniform since $\|Y\|_F\le1$. Thus $y^*My\ge-q(D)\ge-L(s)-o(1)$ for the selected tangent replacements. Averaging the bounds for each lost direction and retaining $q(N)\ge0$ gives
$$6rt-2ds\ge2rt-pL(s),\qquad ds\le2r(r-s)+pL(s)/2.$$

Put $b=r/(3r-2)$. Since $L(b)=2(1-b/r)$ and the right side divided by $s$ strictly decreases on $0<s\le r$, we have $s\le b$ if
$$d\ge [2r(r-b)+p(1-b/r)]/b.$$
In order $(r,p)=(4,7),(4,6),(3,5),(3,4)$ this gives the four integer cutoffs. The case $s=0$ already suffices.

**Protocol.** The limiting matrices satisfy $\|Z-I\|_F^2\le 3b$ and all balance tests including the separator. Varying that separator shows by strict separation that the compact convex hull of admissible $XX^*/t$ without the separator constraint contains $I/d$. At most $d^2$ effects suffice by affine dimension. Take their transposes with weights multiplied by $d$. This leaves Bob's three matrices proportional to $U_iX$. By the Gram ball lemma in #3127, $Z$ decomposes into positive summands supported on pairs, grouped one per pair. The off-diagonal block of each pair is therefore traceless. Pulling this decomposition back through the support inverse of $W_X$ realizes a measurement with at most two orthogonal surviving states per branch. A zero-diagonal basis for the traceless cross matrix refines Bob's outcome so Alice can finish locally, as in §4 there. The two messages and rank limits are unchanged.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
