# A loss of at least one sixth for the published parameter choices

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons #13542](https://github.com/OpenRSI-Foundation/physics-commons/issues/13542) gives a loss of at least $1/[E:\mathbf F_2]$ of the original logical qubits for full individual T addressability on a subcode with affine binary support, including any stabilizer subcode. Its separate one-half bound concerns the specific Pontryagin mechanism. The following improvement for **arbitrary bounded-range diagonal phases** uses the actual spin weight and the common period $2\nu$ of the eight residue degrees. It is uniform in the size of the coefficient field.

**Theorem.** In the setting of [the support bound](support.md), use the parameters of [Li et al., arXiv:2612.39619, §5](https://arxiv.org/pdf/2612.39619#page=47) with $\ell=3$. For all sufficiently large tower members, full individual T addresses on a subcode of dimension $2^k$ with affine binary support require
$$
                     K_{\rm log}-k\ \ge\
               \left(\frac16+\frac{37}{3\nu}\right)K_{\rm log},
$$
where $K_{\rm log}$ is the original logical qubit count. In particular more than one sixth must be lost. The theorem permits arbitrary real angles, local parity bits and arbitrary encoding onto the subcode. It does not assert the existence of an addressable subcode attaining the bound.

## 1. Available degrees and the separation threshold

Write $b_0$ for the jet truncation parameter denoted $b$ in Li et al. and $h_0$ for their vanishing order. The parameter choices in [the paragraph before (5.48), page 47](https://arxiv.org/pdf/2612.39619#page=47) give $h_0\ge2^{2\ell+1}$, $b_0\ge2^{3\ell}h_0$ and $2^\nu>2^{3\ell+5}b_0$. Thus $\nu>30$, and $\nu$ is a multiple of four, so $\nu\ge32$.

The intermediate weight is $w_0=140$ on [page 39](https://arxiv.org/pdf/2612.39619#page=39), and [the paragraph after (5.26), page 41](https://arxiv.org/pdf/2612.39619#page=41) chooses $s_*=2^{20}$ and $w=w_0s_*$. [Proposition 5.8, page 46](https://arxiv.org/pdf/2612.39619#page=46) sets $b_1=2^{\ell-1}b_0$. Finally [page 48](https://arxiv.org/pdf/2612.39619#page=48) gives $n_0=b_1m_0$ and $p_0=n_0w$ with $m_0$ a positive power of two or one. Consequently
$$
                      p_0/b_0\ge 140\cdot2^{22}>2^{29}.
$$

Set $\mu=\nu-28$. In [the local rank calculation, Section 2](https://github.com/QingyunQian/OpenProblemHunter/blob/8d451c4ae4629064561a9f01ac19d64c5e5b88a2/problems/quantum-information/PC-090433-local-phase-obstruction/multi/README.md), every scalar projective evaluation degree $d_j$ in axis $i$ satisfies, with $q=q_i=2^{m_i}\ge2^{6\nu}$,
$$
          d_j\ \ge\ \frac{p_0}{b_0}\frac{q-1}{2^\nu+1}-2\sqrt q-1
                   \ \ge\ q/2^\mu .
$$
For the last inequality divide by $q/2^\mu$. The first term is at least $2(1-1/q)/(1+2^{-\nu})$ and the subtracted terms total at most $2^{1-2\nu}+2^{-5\nu}$. The first inequality follows by keeping $p_0/b_0$ in the displayed degree formula there.

It follows that the separated tensor theorem holds with cyclic distance threshold $\mu$ in place of $\nu+1$. Indeed for a twist difference $j$ with $\mu\le j\bmod m_i\le m_i-\mu$, put $L=2^{j\bmod m_i}$. The degrees of both selected slots are at least $L$ and $q/L$. Thus the exponents $u+Lu'$ from the two evaluation spaces cover consecutive powers through degree at least $q$, exactly as required for joint surjectivity. This argument works independently in every axis. Neither the product and descent calculation nor the [center homology argument](https://github.com/QingyunQian/OpenProblemHunter/blob/8d451c4ae4629064561a9f01ac19d64c5e5b88a2/problems/quantum-information/PC-090433-local-phase-obstruction/multi/box.md) requires any further separation bound.

Thus in [the multivariable relation test](differences.md) threshold $\mu$ suffices in the combined list of at most four powers. The other steps there use only this tensor test for short lists and the dimension bound for longer lists. In particular the fifth difference still vanishes unconditionally. When projecting **three** specified arguments of a third or fourth difference to single-power characters, threshold $\mu+1$ on the three final indices suffices. In a combined list of length at most four, each of those three slots is nonempty, so its ancestors move at most one step. On each axis a pair at distance $\mu+1$ or more retains distance at least $\mu$ before merging. For the direct physical T proof the unmodified threshold $\mu$ already suffices.

## 2. A single common period

The proof of [support.md](support.md) gives a loss of at least $|R|/a$, with $a=[E:\mathbf F_2]$, once the three shifted sets in its (2) satisfy the preceding projection test for both choices of $\epsilon$. We exhibit such a set without multiplying eight separate density estimates.

Put $P=2\nu$, which divides every $m_i$ and therefore $a$. Use
$$
      J=\lfloor(P+1)/3\rfloor,\qquad G=\max(J+1,P-2J),\qquad
      W=P-G-\mu-2=\nu+26-G .
$$
Let $R\subset\mathbf Z/a$ be the inverse image of any interval of $W$ consecutive residues modulo $P$. Enlarge it to $R''=R\cup(R-1)\cup(R-2)$ as in the support proof. For $\epsilon=0,1$, the three offsets $0,J,2J+\epsilon$ modulo $P$ have maximum cyclic gap at most $G$. Their smallest containing arc has length at least $P-G$, measured in steps.

Choose one index in each of $R'',R''+J,R''+2J+\epsilon$. If their pairwise cyclic distances modulo any $m_i$ were all at most $\mu$, they would lie in one arc of length $\mu$ there, since $m_i>3\mu$. This follows by measuring the two other offsets from the first in $[-\mu,\mu]$. Projecting this arc to residues modulo $P$ leaves an arc of length at most $\mu$. But $R''$ projects into an arc of length $W+1$ in steps. Subtracting the latter arc from the former would put all three offsets in an arc of length at most
$$
                        \mu+W+1=P-G-1,
$$
which is impossible. This verifies the required separation **on every original axis**. We used the short common period only after deducing a common arc in the larger cycle.

Finally $G\le P/3+4/3$, so
$$
                 \frac{|R|}{a}=\frac{W}{2\nu}
                     \ \ge\ \frac16+\frac{37}{3\nu}.
$$
The common-kernel argument of [support.md](support.md) gives the claim. This argument concerns fixed parameters of the tower and keeps all local support radii independent of the growing member.

OpenAI Codex assisted with research, proof development and verification.
