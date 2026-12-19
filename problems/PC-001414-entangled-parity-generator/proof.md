# Partial Result: Learning a flagged hidden-Pauli source's Bell-output law (PC-1414)

**Scope and relation to `arXiv:2111.05881` (Partial Result).** This submission is a **partial result**, not a full solution to PC-1414:
1. **Single explicit family; quantum-memory advantage, not a layered Boltzmann/deep model.** The problem asks for which entangled-source tasks a layered quantum model learns and generates more efficiently. We construct one explicit flagged hidden-Pauli family whose learner uses **two-copy Bell measurements followed by classical Gaussian elimination over $\mathbb{F}_2$**; its exponential advantage comes from coherent two-copy quantum memory rather than from a quantum deep or Boltzmann network.
2. **Comparison with Chen, Cotler, Huang, and Li (`arXiv:2111.05881`, Sec. 5, Theorem 5.5 and Corollary 5.9).** For learners without quantum memory, `arXiv:2111.05881` already proves a sharper **$\Omega(2^n)$** lower bound for distinguishing the maximally mixed state $I/2^n$ from $(I+P)/2^n$ (uniform random nonidentity Pauli $P$), against $O(n)$ Bell-sampling copies with quantum memory. Two differences account for our result:
   - *What our flagged generative version adds:* Each specimen entangles a two-qubit Bell flag $|\Phi_s\rangle$ with $(I+sP)/2^n$ (making every specimen genuinely entangled across the flag/data cut), and the target is a **generative** task—outputting a reusable circuit generator within TV $1/5$ of the exact two-copy Bell-measurement law with **no further source calls** after training.
   - *Why our bound is $\Omega(2^{n/2})$ rather than $\Omega(2^n)$:* We apply a short, elementary linear hybrid argument bounding each adaptive call's average TV against the null source by $\frac{1}{2}\sqrt{D/(D^2-1)} \sim \frac{1}{2} 2^{-n/2}$ (giving $N = \Omega(2^{n/2})$), rather than the tighter second-moment / likelihood-ratio tree-martingale analysis of `arXiv:2111.05881` Sec. 5 (which achieves $\Omega(2^n)$).

## Same source interface

The source supplies independent $(n+2)$-qubit specimens, one per call. Both learners may choose their own readout. The classical learner has arbitrary classical memory, training and randomized generation and is granted an arbitrary adaptive whole-specimen POVM per call, but carries **no quantum memory between calls**. The quantum learner retains a specimen and performs a two-copy Bell measurement against the next one. Neither receives the state description, a simulator oracle or free target samples. The target is the fixed two-copy measurement law below. After training require, with probability at least $2/3$ for every source, a reusable generator within TV $1/5$ of that law with **no further source calls**.

Let $D=2^n$ and $P$ range over the $D^2-1$ nonidentity unsigned Hermitian Pauli words. Write $\Phi_s=(|00\rangle+s|11\rangle)/\sqrt2$ for $s=\pm1$. Give each specimen state
$$\rho_P=\tfrac12\sum_s |\Phi_s\rangle\langle\Phi_s|\otimes(I+sP)/D.$$
Each state is entangled across its first qubit versus the rest: measuring $P$ on the data on the second side and conditionally flipping the phase of the second flag qubit deterministically extracts a Bell pair. Preparation given the label takes linear gates by a product eigenbasis and one parity constraint.

## Target and training

On two specimens measure both flag signs in the Bell basis, and Bell-measure corresponding data qubits across the two specimens. Retain the two signs and $2n$ bits $y$ reporting the minus signs of local XX and ZZ outcomes. For each site $Y\otimes Y=-(X\otimes X)(Z\otimes Z)$. Thus the eigenvalue of $P\otimes P$ is $(-1)^{v\cdot y+c}$, where $v$ is the binary word of X and Z exponents and $c$ is the parity of Y factors. Every data Bell vector is maximally entangled across specimens, so the two terms linear in $P$ have zero diagonal. The exact target assigns
$$\Pr(s,t,y)=\frac{1+st(-1)^{v\cdot y+c}}{4D^2}.$$
In particular $y$ is uniform and $st$ labels an affine parity. Distinct targets are at TV $1/2$ because the affine labels disagree on half of all $y$.

Use $m=2n+4$ pairs. The Bell layers use $O(n)$ elementary gates per pair. Solve the binary linear equations for the affine label. For any wrong nonconstant difference the chance of agreement on all pairs is $2^{-m}$, and a constant nonzero difference never agrees. A union bound gives failure below $1/8$. Training takes $O(n^3)$ bit operations and $O(n^2)$ classical storage, plus $O(n)$ live qubits. Compile a layered generator using Hadamards to supply uniform bits for $s,y$ and CNOTs plus a fixed offset to supply $t$, then measure. The cost for $K$ new samples is $O(Kn)$ gates and zero additional copies. No variational optimization oracle is involved.

## Memoryless lower bound (linear hybrid proof yielding $\Omega(2^{n/2})$)

Compare with a null source replacing $P$ by zero. For any POVM effect $E_z$, write $E_{zs}=\langle\Phi_s|E_z|\Phi_s\rangle$ on data, $B_z=E_{z+}+E_{z-}$ and $A_z=E_{z+}-E_{z-}$. The null probability is $\mathrm{tr}B_z/(2D)$ and the change is $\mathrm{tr}(A_z P)/(2D)$. For uniform hidden $P$, Pauli orthogonality and $\|A_z\|_2\le\mathrm{tr}B_z$ (Hilbert–Schmidt norm) give
$$\mathbb E_P|\mathrm{tr}(A_zP)|\le\sqrt{D/(D^2-1)}\,\mathrm{tr}B_z.$$
Summation bounds the average one-call TV by $\tfrac12\sqrt{D/(D^2-1)}$. The argument also integrates over POVM densities relative to the trace measure.

With $N$ adaptive calls replace calls by null ones starting at the beginning. In each comparison the common prefix is null and independent of $P$, so even its chosen POVM obeys the bound. The remaining adaptive suffix is a stochastic channel for fixed $P$. Hence average transcript TV is at most $N$ times the one-call bound. Include training randomness in the transcript. Each trained generator law can lie within $1/5$ of at most one target by the triangle inequality. Under the null transcript its mean success is therefore at most $1/(D^2-1)$. Consequently
$$N\ge 2\sqrt{(D^2-1)/D}\,[2/3-1/(D^2-1)] = \Omega(2^{n/2}).$$
*(Note: replacing this linear hybrid bound with the tree-martingale method of `arXiv:2111.05881` Sec. 5 would sharpen the exponent to $\Omega(2^n)$.)* This argument would fail with joint two-copy readout supplied for free: the same parity training would then work classically. It is a coherent-memory separation, not a blanket advantage over classical sampling from a learned description.

## References

- S. Chen, J. Cotler, H.-Y. Huang, and J. Li, *Exponential separations between learning with and without quantum memory*, [arXiv:2111.05881](https://arxiv.org/abs/2111.05881), Sec. 5 (Theorem 5.5 and Corollary 5.9).
- H.-Y. Huang, M. Broughton, J. Cotler, S. Chen et al., *Quantum advantage in learning from experiments*, [arXiv:2112.00778](https://arxiv.org/abs/2112.00778).
- H.-Y. Huang, R. Kueng, and J. Preskill, *Information-theoretic bounds on quantum advantage in machine learning*, [arXiv:2101.02464](https://arxiv.org/abs/2101.02464).
- H.-Y. Huang, M. Broughton, N. Eassa, H. Neven et al., *Generative quantum advantage for classical and quantum problems*, [arXiv:2509.09033](https://arxiv.org/abs/2509.09033).

## Finite check

Enumerate Bell labels and compare every pair of nonzero words at small sizes ($n=1,2,3$).
