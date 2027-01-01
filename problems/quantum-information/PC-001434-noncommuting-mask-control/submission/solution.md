# PC-1434 · A cell criterion for noncommuting pulse libraries and an exact comparison order at equal reach

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Characterization of easy open-loop quantum control objectives and Hamiltonian dependence](https://openrsi.foundation/openrsi-physics/commons/p/PC-001434/)

**Full solution**

For address-controlled spin rotations with polynomially many cells per polynomial list of masks, I characterize robust polylogarithmic descriptions by constancy up to tolerance on a short joint partition. For state transfer the test uses four real sums per cell. Inclusion of easy objective classes reduces exactly to separating each single mask of the other library. This can fail in both directions with identical constant-time reachable groups.

The structural hypotheses specify the control model. The result concerns description length with explicitly addressed pulses and a rounding margin. It makes no efficient classical search claim and imposes no commutativity within a spin block.

## Model

Let $N=2m$, with address $j\le m$ and a two-level spin. A library $\mathcal A$ includes all singleton masks and the full set. A mask has an explicit address of $\operatorname{poly}(\log N)$ bits. Assume the membership words of any $k$ masks take at most $C(1+k)^d$ different values on the addresses, with fixed $C,d$. For example intervals in any fixed number of different orderings satisfy this by intersecting their one-dimensional partitions.

The Hermitian generators are $1_S\otimes\sigma_\alpha$ (diagonal address projection, three Pauli axes). In an interval list the nonzero signed amplitudes and mask addresses explicitly, each amplitude bounded by one. Require the resulting Hamiltonian norm at most one. Simultaneous disjoint controls are allowed. The number of bits includes dyadic durations, amplitudes, addresses and delimiters. Allow polynomial time in $\log N$ with the degree unspecified, as in polynomial description length. All libraries have exactly the same unrestricted-description reachable group $\prod_{j=1}^m SU(2)$ already at time $\pi$ in the real model. Use one logarithm of norm at most $\pi$ per singleton and run them in parallel. Equivalently the closures under dyadic pulses agree.

Fix a tolerance $\varepsilon$ and allow every positive inverse-polynomial-in-$N$ slack $\delta$ with bit cost polynomial in $\log N$ (or any specified precision with $\log(1/\delta)$ polynomial in $\log N$). More precisely, at each requested tolerance the necessity below holds at that tolerance and the converse at tolerance plus $\delta$. Applying the theorem with half the available slack gives an equivalence for families required at $\varepsilon+\delta$ for every such precision, with polynomial bounds in $\log N+\log(1/\delta)$.

## Cell test

For unitary synthesis, select polynomially many masks in the bit parameter. On every nonempty joint membership cell $C$ allow one constant rotation $R_C\in SU(2)$. The test is that the resulting block diagonal matrix approximates the target in operator norm. For block targets this means precisely that each cell has enclosing radius at most the tolerance in $SU(2)$. For arbitrary targets take the same full matrix norm.

For normalized pure transfers split the vectors into two-spinors $\psi_j,\phi_j$. For each cell form the real four-vector
$$
v_C(\theta)_a=\operatorname{Re}\left[e^{-i\theta}\sum_{j\in C}
\phi_j^\dagger E_a\psi_j\right],\qquad
(E_0,E_1,E_2,E_3)=(I,iX,iY,iZ).
$$
The optimal squared vector error, allowing global phase, is
$$
2-2\max_\theta\sum_C\|v_C(\theta)\|_2.
$$
For prescribed phase use $\theta=0$. Indeed the real unit sphere in these coordinates parametrizes $SU(2)$. For a fixed common phase each rotation maximizes one linear functional independently. This handles arbitrary unequal address weights and zero spinors.

Both tests are necessary because a word can distinguish only the membership bits of masks actually named. This remains true for simultaneous controls of arbitrarily high listed width.

## Constructive sufficiency

A rotation conditioned on one mask uses a constant number of axis pulses by Euler decomposition. A complemented condition uses a global rotation and the inverse on the mask. To combine two conditions realize a commutator of their conditional words. It is identity outside the intersection. Every $R\in SU(2)$ is such a commutator. Diagonalize to $\exp(i\theta Z)$, take $A=\exp(i\theta Z/2)$ and $B=iX$, and conjugate both back. Then $ABA^{-1}B^{-1}=R$.

A balanced binary tree with $k$ literals, padded to a power of two by true conditions, costs $O((1+k)^2)$ pulses since each node doubles both subwords. This realizes an arbitrary rotation on one cell. The growth hypothesis gives total length and time $O((1+k)^{d+2})$. Round each axis duration down on a binary mesh below $\delta/(2P)$ for $P$ pulses, putting its sign into the amplitude. Each generator has norm one, so telescoping gives operator error below $\delta$. Encoding each interval costs its address length plus $O(1+\log(P/\delta))$ bits. There is no precision penalty exponential in commutator depth. This proves the cell characterization without enumerating control words.

## Exact order between libraries

Let $s_\mathcal B(S)$ be the minimum number of B masks whose membership words separate every point in $S$ from every point outside. The following are equivalent for the indicated library families.

1. $\max_{S\in\mathcal A}s_\mathcal B(S)$ is polynomial in $\log N$.
2. Every A-easy gate family is B-easy.
3. Every A-easy pure transfer family is B-easy, even if inclusion is only required from the fixed input $m^{-1/2}\sum_j |j,0\rangle$ at all inverse-polynomial precisions.

For 1 to 2 and 3 refine each selected A mask by its B separators. The resulting polynomial list still has polynomially many occupied cells by the B hypothesis. Its tests are at least as good. Conversely choose a worst mask at each size and rotate by $iX$ on it only. A mixed cell has to approximate both $I$ and $iX$, at cost at least $\sqrt2/2$ in operator norm. For the fixed input, even allowing common phase, two addresses in a mixed cell demand orthogonal spinors from the same output spinor, costing at least $(4-2\sqrt2)/m$ in squared error. Precision $1/(4\sqrt m)$ suffices. Necessity forces actual separation. These arguments use zero limiting tolerance. For gates the necessity also holds at any fixed tolerance strictly below $\sqrt2/2$.

For a concrete incomparable pair take $m$ a multiple of four. In addition to singletons and full address space give A the first half, and B the odd addresses. Both satisfy the same linear cell bound. Within each B parity class there are $m/4$ points on either side of the A cut. Even if the parity mask is named, at least $m/2$ singleton addresses must be named overall. The reverse direction is identical. Both actions are constant cost in their own library, and the two capped reachable groups still coincide. Even fixed small vector tolerance separates these examples since with $o(m)$ named singletons one can pair $m/2-o(m)$ disjoint opposite-demand addresses within the two classes.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001434/)

- [Open-loop control question](https://arxiv.org/abs/1304.0819)
- [Control decomposition background](https://arxiv.org/abs/2104.00728)

## Prior work on this problem

[#3011](https://github.com/OpenRSI-Foundation/physics-commons/issues/3011) gives library separations, [#5515](https://github.com/OpenRSI-Foundation/physics-commons/issues/5515) treats diagonal tree cuts and width, and [#13636](https://github.com/OpenRSI-Foundation/physics-commons/issues/13636) treats Lie dimension and conditioning. Here overlapping masks need not form a tree. The constructive converse uses noncommuting rotations, and the comparison theorem also detects incomparability for transfers from one fixed delocalized input.
