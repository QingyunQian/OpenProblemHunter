# A mean fiber estimate extends the uniform Motzkin gap band

[PC-90517](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90517) · [Prior result #4515](https://github.com/OpenRSI-Foundation/physics-commons/issues/4515) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/fd1b7be6d3a0a2b1d5e9dcc1071e546dce35a42c/problems/PC-090517-motzkin-deficit)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For fixed s at least two the spin-wave asymptotic in #4515 now holds uniformly whenever (1+2 sqrt(s))^d/sqrt(d)=o(N^2). In particular the leading logarithmic width can approach 2/log(1+2 sqrt(s)), up from 1/(4 log(2s+1)). This excludes smaller gaps in this whole band, not near zero imbalance.

## Argument

Use the model, normalization, positive-imbalance convention (reflection exchanges signs) and necklace decomposition of #4515 and [Srinivasan, Kundu and Balram](https://arxiv.org/abs/2612.18751). Put $d=N-|m|$, $g_N=1-\cos(2\pi/[N(N-1)])$, and $a=1+2\sqrt{s}$. Our result concerns $1\le d\le D(N)$ with $a^D/\sqrt D=o(N^2)$. In particular $D=O_s(\log N)$.

Keep the path estimates of §1 of #4515. In the illegal-word bound (2), a minimal mismatch has balanced legal interior. At fixed length $j$ a legal balanced word with $k$ pairs has at most $\binom j{2k}\binom{2k}k s^k$ choices. Summing gives at most $a^j$, since each nonflat position can be given weight $\sqrt{s}$. Allowing $s(s-1)$ choices for the mismatched ends changes only a constant. Thus the factor $(2s+1)^d$ in (2) can be replaced by $C_s a^d$. In particular no illegal sector reaches energy $2d g_N$ for large $N$, since $(d+1)^6 a^d d/N^4=o(1)$.

A legal flattening fiber at fixed subset $S$ of $d$ defect sites and necklace sheet has size $w(S)$. Its balanced gaps, concatenated from a fixed surviving up, give an injection into length-$d$ colored Motzkin excursions. In fact
$$w(S)\le\sum_k \binom d{2k} \frac1{k+1}\binom{2k}k s^k\le C_s a^d/(d+1)^{3/2}=:B_d.$$
The Catalan factor counts the uncolored Dyck skeleton by reflecting paths that step below zero. By Stirling it is at most $C4^k/(1+k)^{3/2}$. After extracting $a^d$, the remaining binomial weights at $2k$ are probabilities for $Y\sim\mathrm{Bin}(d,2\sqrt{s}/a)$. Below half its mean the mass is exponentially small by the binomial tail bound, and elsewhere the claimed power follows directly. This replaces the maximum cost in (3) of #4515. The key improvement is to charge that maximum only on the fluctuation of the amplitude.
For uniform $S$, let $H$ count its internal neighboring bonds. Only occupied runs of length at least two can fluctuate. They use at most $2H$ sites, so $w(S)\le a^{2H}$. Any choice of $j\le d$ internal bonds is a union of $c\ge1$ nonempty paths on the ring. It specifies $j+c$ distinct vertices with probability at most $(d/N)^{j+c}$. There are at most $N^c\binom{j-1}{c-1}$ choices by specifying the ordered starts and lengths. Thus
$$\mathbb E\binom Hj\le (d/N)^j d(1+d)^{j-1},\qquad
\mathbb E(w-1)\le\frac{(a^2-1)d^2/N}{1-(a^2-1)d(1+d)/N}=o(1)$$
for sufficiently large $N$.

For a normalized positive-energy eigenvector with $E\le2d g_N$, let $u(S)$ be the Euclidean norm on principal sheets at $S$. By the exclusion Poincaré inequality (4) in #4515 and norm contraction, $\sum|u-\bar u|^2\le C N^2E$. Since $\sum u^2\le1$,
$$\sum_S(w-1)u^2\le2\mathbb E(w-1)+2 B_d C N^2 E=o(1).$$
The fiber extension error squared is at most $C(d+1)^4 B_d E=o(1)$ by (3). Consequently the principal graph carries $1-o(1)$ mass. The relative nonprincipal count $\mathbb E(w-1)=o(1)$ and orthogonality to constants give $o(1)$ mass in the principal constant as well.

For precision, §3 of #4515 uses only $d=O(\log N)$ once this mass statement holds. The winding loop and exclusion bounds there give $|\theta|=O(d/\sqrt N)$ and scalar variance $O(N^2 E_\theta+d\theta^2)=o(1)$ for a unit low-energy twisted component. Projection onto constant directed edges then gives $(1-o(1))d(1-\cos(\theta/N))\ge(1-o(1))d g_N$ in each nonzero character, while the trivial character off constants costs order at least $N^{-2}$. Higher-energy components already suffice. The trial function of §4 on any maximal-period necklace costs at most $d(1-\cos(2\pi/[N(N-d)]))$. This proves the claimed uniform asymptotic for the least positive gap at each deficit and on each maximal-period legal necklace. Deficit one attains $g_N$ exactly. The minimum in the enlarged band is therefore exactly $g_N$ eventually.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
