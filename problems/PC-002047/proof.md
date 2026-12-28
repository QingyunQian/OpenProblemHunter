# A fixed-law support test and an example of losing reflection protection

The continuity argument tests each interpolation at the same supported configuration. If a path of laws expels that point from the support, even a closing there gives no contradiction to the gap hypothesis on the remaining ensemble. Thus Section 1 requires its fixed-law assumption throughout.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9704#issuecomment-8112134790) points to [Ma and Wang, Definition 2 and Sec. I](https://arxiv.org/abs/2209.02723) for deformable laws and loss of protection solely by average symmetry. The explicit short-range path illustrates that result. The support criterion tests the additional restrictions needed by the fixed-law argument.

The probability law of a symmetry-breaking perturbation being invariant does not by itself prescribe the allowed interpolations of ensembles. This matters **even for independent disorder, a strictly local Hamiltonian and a gap of one**. I give criteria with explicit path hypotheses, including a support condition that works for arbitrary interacting phases. These are statements about quenched Hamiltonians. I do not replace them by the disorder-averaged density matrix.

## 1. A fixed configuration in the support

Let $G$ be the spatial group and $K$ the exact internal symmetry (including parity for fermions). Fix the geometry, microscopic representation and any stabilization convention once for both the clean and disordered problems. Use compatible finite closed samples, for example periodic boxes, and a continuous local Hamiltonian rule
$$
H_s(g\eta)=U_g H_s(\eta)U_g^{-1},\qquad [H_s(\eta),K]=0 .
$$
Here $s\in[0,1]$, $\eta$ is quenched, and the spatial action on disorder includes how the local labels transform. Assume interactions have the same size-independent locality and path regularity as used for clean equivalence. Require a common positive gap above the specified ground band for almost every realization at each size and path parameter, independent of all three. In the uniquely gapped case this means a common lower bound on $E_1-E_0$. The path uses a fixed disorder law. Endpoints representing clean phases can be disorder-independent or joined to them by such paths.

**Fixed-support criterion.** Suppose the support contains a compatible configuration $\eta^0$ fixed by a subgroup $H\subseteq G$ on each sample. Distinct clean $H,K$ phases cannot be joined. For $H=G$ the map from clean phases is injective and two clean endpoints are equivalent precisely when clean-equivalent.

In fact, at fixed size and $s$, the gap is continuous in the labels. A strict violation at $\eta^0$ would hold on an open set of positive probability. Thus the path restricted to $\eta^0$ has the same gap and is an exact $H,K$ path. This argument uses no positive probability for the particular configuration and takes no union over uncountably many null sets. The converse for $H=G$ takes the clean path constant in the labels. The proof also works for a specified isolated band of fixed rank with uniform splitting bounds by applying continuity to its bounding eigenvalues.

There is a useful full reduction for disorder spaces admitting a *local equivariant contraction* $r_s$ from the identity to $\eta^0$, with image in the support and with the required path regularity. Every such ensemble is equivalent to its evaluation at $\eta^0$ by $H(r_s\eta)$. In particular independent bounded couplings in a full box with linear signed permutation action can be scaled to zero. This conclusion requires the uniform support gap. Merely having a typical bulk mobility gap is insufficient.

**Boundary test.** Make the same assumptions for a termination preserving $H$, including the disorder on the boundary. If the evaluated clean system admits no uniformly gapped $H,K$-symmetric boundary with unique short-range entangled ground state, neither does the random system in the uniform class with a continuous local boundary rule and uniform short-range entanglement in the clean sense. For example, with bounded-depth disentanglers of fixed range the property of admitting such a circuit at fixed size is closed: there are finitely many circuit layouts and compact gate spaces. The gap and ground projection are continuous so it persists at the fixed configuration. This excludes a uniform featureless termination. It does not imply that a typical boundary has a delocalized zero mode.

One can quantify the difference. If changing each coordinate by at most $r$ changes each of $cV$ local terms by at most $Jr$, the gap changes by at most $2cVJr$. A clean finite-size crossing on the fixed slice implies probability at least $\Pr(\|\eta-\eta^0\|_\infty<\epsilon/(2cVJ))$ of gap below $\epsilon$ at that parameter. This can be extremely small. The distinction is observable as a support statement, not necessarily in the averaged gap.

## 2. A loss of reflection protection with strictly local independent disorder

Put two qubits $L_j,R_j$ per cell in a periodic chain. Reflect about a bond center, reversing the cells and interchanging $L,R$. Orient each disjoint pair $(R_j,L_{j+1})$ to the right. Reflection reverses the order of its factors. Use $K$ trivial. On bond $j$ take the projector Hamiltonian
$$
1-|\psi_j\rangle\langle\psi_j|,\qquad
|\psi_j\rangle=\cos s\,|S\rangle+\eta_j\sin s\,|00\rangle,\quad
|S\rangle=(|01\rangle-|10\rangle)/\sqrt2 ,
$$
where $0\le s\le\pi/2$ and the $\eta_j$ are independent fair signs. These are interacting two-spin terms on disjoint factors, with unique global ground state and exact gap one. Reflection maps the projectors to the reflected bonds with **negated** labels because the singlet changes sign. The law is invariant at all $s$. Typical infinite samples at intermediate $s$ are not invariant. Both endpoints are deterministic.

The clean endpoints differ even on all odd rings: the product of intercell singlets has reflection eigenvalue $-1$, the polarized product has $+1$. A unique symmetric ground state cannot change this discrete eigenvalue on a gapped path. In the infinite-chain inversion description the same distinction appears at a reflection bond: the Schmidt pairing is alternating for the crossing singlet and symmetric for the product. The finite-ring argument uses common microscopic representations and the same trivial spectator ancillas at both ends. In this example the support has no fixed lift on the reflection-fixed bond. The sign path removes the distinction with no global random variable and no closure of the gap. An open chain can pin the two unpaired spins with reflected one-site terms. The surviving signature being tested on the ring is a bulk reflection quantum number, not compulsory gapless ends.

For comparison replace each sign by an independent uniform variable on $[-1,1]$, with the same signed reflection. Now every finite neighborhood of the zero configuration has positive probability. No continuous equivariant uniformly gapped rule can connect the same endpoints, by section 1. Simply normalizing the displayed vectors for arbitrary real labels fails exactly at $s=\pi/2,\eta_j=0$. Allowing a discontinuous sign map would change the answer back. These two tests make explicit why assumptions about paths and disorder matter.

## 3. What remains under weaker restrictions

Any distinction protected after forgetting space and retaining only $K$ survives samplewise along uniformly gapped paths of the stated kind: restrict to one realization (use rational $s$ and continuity). If arbitrarily correlated disorder with a global random orientation is admitted for a **finite** point group and clean endpoints are $G$ invariant, this necessary test is sufficient. Conjugate a clean $K$-only path by a single uniform $g\in G$ for the entire sample. It is a covariant ensemble path with the original endpoints and gap. This last converse should not be applied to short-range disorder or to an infinite translation group by postulating a uniform translation.

Thus there is no list based solely on invariance of the probability law. The support and regularity tests give exact answers in the indicated regimes for interacting systems, and an explicit short-range example where the answer changes. I make no classification of intrinsically average phases or all typical-gap ensembles. Compare [crystalline equivalence](https://arxiv.org/abs/1612.00846), [average SPTs](https://arxiv.org/abs/2209.02723), [ensemble and mixed-state distinctions](https://arxiv.org/abs/2305.16399) and [the real-space crystalline construction](https://arxiv.org/abs/2508.02661).
