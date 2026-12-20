# Exact angular operator entropy in interacting ballistic circuits and a uniform localized bound

Qingyun Qian and Huai-Ming Yu

Use base-two entropy on the normalized Hilbert–Schmidt vector with local inner product $\operatorname{tr}(A^\dagger B)/\dim$. Sites and their copies stay together. Work in boxes larger than the light cone before taking large $t$.

## Ballistic family

On every site of $\mathbb Z^d$ use one stationary qubit $A$ and moving qubits for velocities $\pm e_i$, $1\le i\le d$. Each period first applies identical local diagonal phases, then streams each moving species by its velocity. Opposite shifts are a depth-two swap circuit (exchange each plus bit with the next minus, then exchange on site). Choose $B,C$ of velocities $e_1,e_2$. Include the sign $(-1)^{ABC}$ at every site, where letters in exponents are occupation bits. Include arbitrary pair phases between moving species, including those on different axes. These make all directions interact and do not involve $A$.

Integrability here means an exactly solvable ballistic lattice gas. All occupation strings evolve by rigid propagation with an explicit accumulated collision phase. On periodic lattices every sum over translations of a finite pattern of occupations within one species is conserved. The charges commute and centered products on distinct translation orbits are orthogonal at infinite temperature. There are infinitely many independent local extensive charges in the thermodynamic limit. All stationary occupations are individually conserved. The on-site interaction can entangle product inputs, for example by fixing $A=1$ and enabling a controlled sign on two superpositions. The model has no velocity relaxation.

At the origin conjugate $X_A$ by $t$ periods. The streaming permutations cancel between a basis configuration and its flipped partner, and the phase difference gives exactly
$$
 X_A(0,t)=X_A(0)\prod_{j=0}^{t-1} {\rm CZ}\big(B(-je_1),C(-je_2)\big).
$$
No approximation is made. A CZ across a cut is $|0\rangle\langle0|\otimes I+|1\rangle\langle1|\otimes Z$ with equal normalized Schmidt coefficients. All displayed pairs are disjoint on the qubit factors. Thus all Rényi entropies including the von Neumann entropy equal the number $N_t$ of pairs on opposite sides. For a cut through the origin with normal $\nu$ and nonzero first two components, this is $t-1$ when $\nu_1\nu_2<0$ and zero when the product is positive.

More generally stream $A$ too with a velocity $v_A$ (add a compensating species). Choose distinct integer velocities $v_A,v_B,v_C$ with bounded lengths and no other phases involving $A$. Then the flipped input is at $-tv_A$ and its partners are at
$$
 -tv_A+j(v_A-v_B),\qquad -tv_A+j(v_A-v_C).
$$
They still occur once each. The limiting slope is the length of the subset of $u\in[0,1]$ on which the two interpolated points $-(1-u)v_A-uv_B$ and $-(1-u)v_A-uv_C$ lie on different sides. The error in $N_t$ relative to $t$ times that length is bounded by a constant by interval counting, with the boundary assigned consistently. Replacing the sign by phase $e^{i\alpha ABC}$ multiplies the entropy per separated pair for a raising operator by $h_2((1+|\cos(\alpha/2)|)/2)$, by singular values of the normalized matrix with rows $(1,1)/2,(1,e^{i\alpha})/2$.

Every fixed local operator expands into a constant number of matrix units. Each matrix unit changes only a bounded number of streaming trajectories. Phases away from these trajectories cancel. Only a bounded number of local factors per period enter the resulting diagonal function. The union contains $O(t)$ input qubits, so the entropy is $O(t)$ for every cut. This proves sharp worst-case order and $o(t^d)$ for the entire family.

## Coherent fragmentation in one dimension

Keep $A$ stationary with $B,C$ streaming right and left. Use only the same cubic interaction. Put a stationary qubit on each bond controlling whether its streaming exchange is performed. If the bit is one omit that exchange, keeping the on-site exchange. Occupations reflect at such barriers and cannot cross them. This defines a translation-invariant finite-range circuit on a larger local space. At infinite temperature almost every sector consists of finite intervals. Arbitrary local phases can involve all three occupations inside a site. Repeated collisions are allowed.

For $X_A(0,t)$ the barrier bits remain diagonal and only the interval containing zero matters. Label the distances in traversable bonds to the left and right ends by $l,r\ge0$. The cylinder projector specifies $l+r$ zeros and two ones. The normalized squared operator norm in this branch is $2^{-l-r-2}$, independently of time, since within it the evolved operator is unitary. Orthogonality holds in operator space. Retain just $l,r<L$. The discarded squared norm is at most $2^{1-L}$ and the retained sum is supported on at most $2L+3$ cells, assigning a bond to its left site. Each cell has four qubits, so the Schmidt rank is at most $R_L=2^{8(2L+3)}$. This is an approximation to the coherent vector, with no measurement of barriers.

By optimal Schmidt truncation, the descending squared Schmidt spectrum has mass beyond $R_L$ at most $2^{1-L}$. Group the indices up to $R_1$, then in successive blocks up to $R_{L+1}$. The block label has bounded mean by the geometric tail and hence bounded entropy (compare with a geometric law). The conditional entropy is at most $\log_2 R_{L+1}=O(L+1)$ in each block, giving a uniform bound on the total. These estimates also pass from finite volumes by first taking boxes beyond the light cone. Thus interacting localization alone, when it includes exact fragmentation, does not force positive logarithmic growth. We make no assertion of stability of this fragmentation to barrier-changing perturbations.

## Sources

- [PC-5665](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5665)
- [Classical Simulability from Operator Entanglement Scaling](https://arxiv.org/abs/2603.05656)
- [Operator delocalization in disordered spin chains via exact MPO marginals](https://arxiv.org/abs/2601.12446)
