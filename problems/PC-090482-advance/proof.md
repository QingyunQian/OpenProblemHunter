# A transverse-mask entropy bound above 1.4237 T gates per control

[PC-90482](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90482) · [Prior result #4316](https://github.com/OpenRSI-Foundation/physics-commons/issues/4316) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/30d6fdabf555974ce7bbe646d4a2243981915b57/problems/PC-090482-adaptive-t-count)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For exact adaptive synthesis with arbitrary stabilizer workspace the liminf slope c* is at least the unique root c in (4/3,8/5) of c h₂(3−4/c)=1, approximately 1.4237102577. We give an integral finite-size obstruction as well. This improves the 4/3 bound in the problem, without deciding the optimum.

## Argument

We use the target state and stabilizer projection picture from [#4316](https://github.com/OpenRSI-Foundation/physics-commons/issues/4316). The previous slope argument in the problem uses a single dyadic denominator. The new point is that **simultaneously** realizing all the small-denominator-valuation Paulis requires exponentially many distinct nearly full transverse masks. We count masks after taking the stabilizer quotient. Background on the two individual monotones is in [Beverland et al.](https://arxiv.org/abs/1904.01124).

### Branch bookkeeping

Suppose the worst-case cost is n. Provide n copies of $|T\rangle=(|0\rangle+e^{i\pi/4}|1\rangle)/\sqrt2$, injecting gates by Clifford operations and measurements with Clifford corrections. On plus inputs the desired output is the uniform-amplitude sign state $\psi_N$ with one minus sign. Every occurring terminal branch gives this pure output up to phase. Refine discards, unused inputs and any leftover workspace by computational measurements so the other factors are stabilizer states. Classical random choices can be fixed at a successful setting by exactness.

A branch can be stored as an outer Clifford acting on a stabilizer projector on the T inputs tensored with fixed stabilizer ancillas. Start with the identity projector. Pull each measured Pauli through the outer Clifford. If it anticommutes with some stored signed generator G (including ancilla stabilizers), then for signed outcome Q its normalized effect is $(I+QG)/\sqrt2$, a Clifford. Otherwise strip off any ancilla stabilizers and append the commuting projection on the resource register. These steps apply to the normalized projected state. In particular the latter step uses the **conditional** probability for the new projection, and the former does not change the stored projection at all.

Let p denote the expectation of the stored projector on the original resource product. All such p lie in $\mathbb Q(\sqrt2)$. At a commuting split the child values sum to p. At an anticommuting split each child keeps p and we can choose either. Write $[p]_0$ for the rational coefficient in $p=a+b\sqrt2$ and $v_2$ for the usual rational valuation with $v_2(0)=+\infty$. Starting at one we can follow a branch keeping
$$
 v_2([p]_0)\le 0.
$$
Indeed if both rational parts at a split were divisible by two in the local ring then so would be their sum. A chosen child with nonzero rational part necessarily occurs since these are projector probabilities. This selection does not identify p with the total probability of the classical transcript.

Complete the terminal projection by the entire signed stabilizer of the projected pure state, with no change in p. The target has trivial Pauli stabilizer for $N\ge4$ by the spectrum below. Counting independent stabilizers before and after the final Clifford and subtracting the fixed ancillas, the completed resource stabilizer H has rank $k=n-N$. In particular $n\ge N$. Its logical Pauli labels $H^\perp/H$ correspond symplectically to the target labels. To see this, include the ancilla stabilizers before conjugation. The centralizer quotient of this full group reduces on the input to the resource quotient and on the output to the N target qubits, since stabilizer factors contribute trivial quotients.

### Many expensive labels

Use target Pauli labels $(x,z)$ for shift and phase bits. For $x\ne0$ the discrete phase derivative differs from one at precisely the marked string and its translate by x. The Walsh sum gives, in magnitude,
$$
 1-2^{2-N}\quad(z=0),\qquad
 2^{2-N}\quad(z\ne0,\ x\cdot z=0),\qquad 0\quad(x\cdot z=1).
$$
At zero shift only identity survives. Thus $(2^N-1)2^{N-1}$ distinct labels have real rational expectation r of valuation $2-N$, taking Hermitian representatives. Signs are immaterial.

For each such label lift back to any commuting resource representative P. Up to sign, expanding the projection gives
$$
 2^k p r=\sum_{h\in H}\langle T^{\otimes n}|P h|T^{\otimes n}\rangle .
$$
On the right a Z factor kills the term. If there are w transverse letters (X or Y) and otherwise identities, the term is $\pm 2^{-w/2}$ since P and h commute. Odd w contributes nothing to the rational part. The left rational part has valuation at most $k+2-N$. The valuation of a sum cannot be smaller than all summands' valuations. Hence **each** required coset contains a representative with even w satisfying
$$
 w\ge 2(N-2-k)=4N-4-2n.
$$

Define the binary mask of a physical Pauli to mark its transverse positions. The mask map on the centralizer descends to a linear map on the quotient when taken modulo masks of H. Its kernel consists exactly of classes admitting a pure Z representative, by multiplying by the appropriate stabilizer. These classes commute pairwise, so form an isotropic subspace of dimension at most N in the nondegenerate $2N$-dimensional quotient. A fixed physical mask can therefore serve at most $2^N$ required classes, irrespective of phase choices or degeneracy. Rounding the number of needed masks up gives the integer necessary condition
$$
 \boxed{\displaystyle
 \sum_{\substack{0\le w\le n,\ w\ {\rm even}\\w\ge 4N-4-2n}}
 \binom n w \ \ge\ 2^{N-1}.}
$$
For example $N=20,50,100$ require at least $28,71,142$ resources respectively. The small-N exact search in #4316 is stronger at its particular sizes.

### Asymptotics

The allowed masks omit at most $3n-4N+4$ sites. Negative budgets are impossible. When their fractional size x is at most $1/2$, the binomial volume is at most $2^{n h_2(x)}$ by weighting the terms by the Bernoulli-x mass of each word. Along any subsequence with limiting ratio $c<8/5$ we obtain $c\ge4/3$ and $c h_2(3-4/c)\ge1$ by continuity, including the endpoint at zero fraction. The function is strictly increasing from zero to $8/5$ on the stated interval. The check script brackets the unique root between 1.423710 and 1.423711 by integer comparisons. The proof does not assume nonadaptive signs or postselection in the implemented gate.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
