# PC-10428 · Spin-dependent symbolic scars and a periodic interferometer with matched initial population

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10428) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9797#issuecomment-8159484488) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/063587fae701b74cbe2ea3f683ba1c71f4f30d39/problems/PC-010428)

The controlled dressing in the prior example commutes with the selected projectors. Its reported change on a held-fixed dressed input was not a comparison of eigenstates. I withdraw that interpretation and use the following replacement benchmark.

## A conditional shift with a basis-invariant change of transition amplitudes

Let $d=e_0$ and let $F_{ab}=i^{ab}/2$ for four symbols. Use the real unit vector $u=(\sqrt{.52},.4,.4,.4)$ and reflection $G=I-2(d-u)(d-u)^T/\|d-u\|^2$. Shift the leading nuclear symbol to the last place with transition matrix $\mathrm{diag}(F_{ba},G_{ba})$ on a two-state spin. The two spin blocks are unitary. This is a conserved spin label, so block simulation remains possible. Unlike the earlier example it cannot be gauged to spin-independent motion by position-dependent spin basis changes. Each edge block transforms by left and right unitaries, preserving both singular values. On the zero-to-zero edge these are $1/2,\sqrt{.52}$, whereas every product with a common nuclear map has equal singular values on each edge.

For $B=F,G$ let $b=Bd$. Then $Bb=d$. Sum the $2k$ products $d^{\otimes(k-j)}b^{\otimes j}$ and $b^{\otimes(k-j)}d^{\otimes j}$ for $0\le j<k$ and normalize to $\psi_B$. Shifting permutes this list, giving eigenvalue one. Our coupled state is $(\psi_F|0\rangle+\psi_G|1\rangle)/\sqrt2$. The uncoupled control has $G$ replaced by $F$ in both the operator and the state.

These states concentrate on the zero symbolic orbit. For a fixed block of $r$ leading digits, the overlap of products at cyclic distance $h\le k$ in the list is $c^h$, $c=\langle d,b\rangle\in(0,1)$. The squared norm of the sum is $2k(1+2\sum_{h=1}^{k-1}c^h+c^k)$. For each fixed signed offset all but $O(r+|h|)$ pairs have both leading blocks of the same type. Half contribute their full overlap to the all-zero projector and half contribute $c^{2r}$ times it, up to the exceptional pairs. Each matrix element is bounded by $c^{|h|}$ because inserting the projector preserves the mixed one-site overlap and reduces the $b,b$ overlap. Summable domination gives limiting probability $(1+c^{2r})/2$. Taking $r$ large second leaves a half atom in the symbolic position marginal. I use scar here in this restricted sense. The $F$ branch is the usual Walsh example, and I do not identify the $G$ branch with a quantization of that same classical map.

## Observable and regular control

Measure the last digit being zero after $t$ steps, with and without deleting coherence between leading digits at time zero. Write the coherent probability as $P(t)$ and the difference as $C(t)$. The electronic state is unobserved. In each block the limiting one-site density is $(dd^\dagger+bb^\dagger)/2$ by the same pair argument. Thus $C(1)$ tends to $(1-\sum_j |b_j|^4)/2$ in each block. The coupled value averages the two limits. This effect is present on the respective eigenstates and arises from spin-dependent nuclear mixing. It does not require transitions between the conserved spin sectors.

As a regular localized control rotate both end digits in their 0,1 plane by $\pi/8$, then swap them. The other digits and spin are spectators. The map has finite period dividing 16. Initialize both ends in $(\sqrt{P},\sqrt{1-P},0,0)$ with $P$ the coupled scar's initial zero probability, and middle digits in $d$. For $\cos^2\theta=P$, $\theta\in[0,\pi/2]$, the coherent output is $\cos^2(\theta+t\pi/8)$. Its range over eight steps exceeds 0.8, while the scar is stationary. The regular control has nonzero first-step contrast $-\sqrt{P(1-P)}\sin(\pi/4)$. The joint diagnostic therefore separates these two trajectories despite interference in both. It does not classify arbitrary regular eigenstates or assign a Lyapunov exponent.


## Scope of the conclusion

A two-state symbolic model with conserved spin. No validation on a molecular Hamiltonian, universal chaos classification or identification of the two blocks with the same classical map is claimed.

[Sources and reproduction](README.md)
